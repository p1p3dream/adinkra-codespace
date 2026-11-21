#!/usr/bin/env python3
"""Compute the actual frozen strict source kernel on the null radical socle."""
import argparse
from collections import defaultdict
from ctypes import CDLL,c_void_p,c_long,c_ulong
from functools import lru_cache,reduce
import hashlib
from itertools import combinations,product
import json
from operator import xor
from pathlib import Path
import struct

import numpy as np

from check_frozen_flat_a3_injectivity import accum
from evaluate_frozen_null_next_frame_potentials import action
from lift_frozen_flat_a3_radical_rank import verify_lifts
from probe_frozen_null_next_frame_hook import exact_raw_metric_columns
from replay_frozen_full_null_physical_lift import PLAN_SHA
from verify_descendant_prolongation_certificate import sha
from verify_frozen_null_next_frame_fock import BUCKETS,OFFSET
from verify_frozen_physical_A3_socle_head import gamma_word

F = tuple(sum(1<<x for x in bc) for bc in combinations(range(11),3))
PRIMES=(65537,131071)


def get_chart(cl,w):
    g=cl["gamma_columns"]
    cinv=cl["C_inverse_columns"]
    C={t:(s,c) for s,(t,c) in enumerate(cinv)}
    bs=[-gamma_word(g,(0,1),s)[1] for s in range(32)]
    cols=[]
    for v in (range(2,11) if abs(w)==1 else [1]):
        for s in range(32):
            if bs[s] != (1 if w>0 else -1):
                continue
            if abs(w)==3:
                cols.append((s,[(v,s,1),(0,s,-w//abs(w))]))
                continue
            j,c=cinv[s]
            k,d=g[v][j]
            z,e=g[0][k]
            t,f=C[z]
            a=-c*d*e*f
            cols.append((s^g[v][0][0],[(v,s,2),(0,t,a),(1,t,-w*a)]))
    assert len(cols)==(144 if abs(w)==1 else 16)
    # Independent gamma-trace check in the pinned raw H chart.
    for _,rows in cols:
        h={}
        exp={}
        for v,s,f in rows:
            j,c=cinv[s]
            k,d=g[v][j]
            accum(h,k,f*c*d*(-1 if v==0 else 1))
            if v:
                j,c=cinv[s]
                k,d=g[v][j]
                z,e=g[0][k]
                t,l=C[z]
                accum(exp,t,-f*c*d*e*l)
        assert not h
        assert exp=={s:coef for v,s,coef in rows if v==0}
    return cols


def canonical(seq):
    return reduce(xor,(1<<d for d in seq),0), (-1)**sum(
        a<b for j,a in enumerate(seq) for b in seq[j+1:])


def templates(cl,metric,wire,w,active_only=True,fast_three_actions=False):
    cols=get_chart(cl,w)
    by=[[] for _ in range(11)]
    for j,(_,pairs) in enumerate(cols):
        for v,s,z in pairs:
            by[v].append((s,j,z))
    cinv=cl["C_inverse_columns"]
    g=cl["gamma_columns"]

    @lru_cache(None)
    def G(mask,s):
        j,c=cinv[s]
        t,d=gamma_word(g,tuple(a for a in range(11) if mask>>a&1),j)
        return t,-c*d*(-1 if mask&1 else 1)

    @lru_cache(None)
    def triple_actions(k,f):
        out=[]
        for e in range(16 if active_only else 32):
            d,cd=G(k,e)
            if active_only and d>=16:
                continue
            if (d>=16 and (d==e or d==f)) or (e>=16 and e==f):
                continue
            word,sgn=canonical((d,e,f))
            out.append((word,2*cd*sgn))
        return tuple(out)

    metric_rows=defaultdict(dict)
    raw_metric=list(exact_raw_metric_columns(cl,metric))
    for j,values in enumerate(raw_metric):
        z={}
        for (d,h),c in values.items():
            a,b=metric["h_component_labels"][h]
            if a==b:
                accum(z,d,c*(-1 if a==0 else 1))
        assert not z
    for v in range(1,11):
        for s,j,z in by[v]:
            for (d,h),q in raw_metric[(v-1)*32+s].items():
                if d<16 or not active_only:
                    x=z*q*16
                    assert x.denominator==1
                    accum(metric_rows[h],(j,1<<d),int(x))

    assert wire[:8]==b"FKSTRA31" and len(wire)==12+28*struct.unpack_from("<i",wire,8)[0]
    A=defaultdict(dict)
    for m,kind,k,l,v,axis,c in struct.iter_unpack("<7i",wire[12:]):
        if kind==2 or (kind==1 and axis not in (0,1)):
            continue
        for s,j,z in by[v]:
            f,cf=G(l,s)
            if active_only and f>=16:
                continue
            if kind==1:
                accum(A[m],(j,1<<f),z*c*cf)
            elif fast_three_actions:
                assert kind==0
                row=A[m]
                scale=z*c*cf
                for word,coefficient in triple_actions(k,f):
                    accum(row,(j,word),scale*coefficient)
            else:
                assert kind==0
                for e in range(16 if active_only else 32):
                    d,cd=G(k,e)
                    if active_only and d>=16:
                        continue
                    radical=[q for q in (d,e,f) if q>=16]
                    if len(set(radical))!=len(radical):
                        continue
                    word,sgn=canonical((d,e,f))
                    accum(A[m],(j,word),2*z*c*cf*cd*sgn)
    A={k:r for k,r in A.items() if r}
    def flat_constraints():
        out=defaultdict(dict)
        for m,terms in A.items():
            if m&3==3:
                # p-wedge-n-wedge-b is not flat on the socle.
                for k,v in terms.items():accum(out[m],k,v)
                continue
            key=m^3 if m&1 else m
            for k,v in terms.items():accum(out[key],k,-v if m&1 else v)
        return {k:r for k,r in out.items() if r}
    rows={h:r for h,r in metric_rows.items() if r}
    tags=[a&15 for a,b in cols]
    if not active_only:
        return tags,rows,{},A
    if w>0:
        assert not A
    if w==-1:
        assert len(A) and not flat_constraints(), (w, tuple(flat_constraints())[:12])
    if w==-3:
        assert A and all(m&3 in (0,3) for m in A)
    return tags,rows,flat_constraints(),A


@lru_cache(None)
def ds(m):
    return tuple(d for d in range(15,-1,-1) if m>>d&1)


def word_tag(m):
    return reduce(xor,ds(m),0)


def stage(rows,tags):
    """Each row has one exact XOR/phase tag in the raw derivative chart."""
    out=[]
    for key,r in sorted(rows.items()):
        t,={tags[k]^word_tag(w) for k,w in r}
        assert all(len(ds(w))%2 for _,w in r)
        out.append((key,t,r))
    return out


@lru_cache(None)
def mapped(w,sector,parity,stag,ttag):
    m=BUCKETS[sector^(stag>>1),parity]
    dst,re,im=action(ds(w))
    target=dst[m]
    assert np.array_equal(np.sort(target),BUCKETS[sector^(ttag>>1),1-parity])
    phase=((ttag&1)-(stag&1))%4
    if phase==0:
        assert not im[m].any()
        coeff=re[m]
    elif phase==1:
        assert not re[m].any()
        coeff=-im[m]
    elif phase==3:
        assert not re[m].any()
        coeff=im[m]
    else:
        raise AssertionError(phase)
    return OFFSET[target],coeff


def matrix(rows,tags,b,p):
    x=np.zeros((16*len(rows),16*len(tags)),dtype=np.int32)
    maxcoeff=max((sum(abs(z) for z in v.values()) for _,_,v in rows),default=0)
    assert maxcoeff<2**31
    for i,(_,t,r) in enumerate(rows):
        for (j,w),z in r.items():
            dst,c=mapped(w,b,p,tags[j],t)
            x[16*i+dst,16*j+np.arange(16)] += (z*c).astype(np.int32)
    # Literal zero/repeated rows do not affect rank. Use a fixed integer
    # first-nonzero pivot convention before dropping sign duplicates.
    nx=np.any(x,axis=1)
    q=x[nx]
    if len(q):
        lead=q[np.arange(len(q)),np.argmax(q!=0,axis=1)]
        q=q*np.where(lead<0,-1,1).astype(np.int32)[:,None]
        q=np.unique(q,axis=0)
    return np.ascontiguousarray(q)


def evaluate(lib,rows,tags,cfg):
    rank=lib.frozen_socle_rank
    rank.argtypes=[c_void_p,c_long,c_long,c_ulong];rank.restype=c_long
    nullspace=lib.frozen_socle_left_nullspace
    nullspace.argtypes=[c_void_p,c_long,c_long,c_ulong,c_void_p,c_long];nullspace.restype=c_long
    reports=[]
    for b,p in product(range(8),range(2)):
        m=matrix(rows,tags,b,p)
        nr,nc=m.shape
        rr=[rank(m.ctypes.data,nr,nc,z) for z in PRIMES] if nr else [0,0]
        assert rr[0]==rr[1]
        report={"sector":[b,p],"rows":nr,"columns":nc,"ranks":rr,
                "matrix_sha256":hashlib.sha256(m.tobytes()).hexdigest()}
        if rr[0]<min(nr,nc) and cfg.lifts:
            m=np.ascontiguousarray(m.T) if nr>nc else m
            for z in (2147483647,2305843009213693951):
                try:
                    cert=verify_lifts(m,nullspace,rr[0],z)
                except ValueError:
                    continue
                break
            else:
                raise ValueError(('need exact basis lift',b,p,nr,nc,rr))
            report['lift']={'prime':z,'side':'right' if nr>nc else 'left',**cert}
        reports.append(report)
    return {"rank":sum(q['ranks'][0] for q in reports),
            "exact":all('lift' in q or q['ranks'][0]==min(q['rows'],q['columns']) for q in reports),
            "blocks":reports}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for n in ("results","library","output"):
        p.add_argument(n,type=Path)
    p.add_argument('boost',type=int,nargs='+')
    p.add_argument('--lifts',action='store_true')
    a=p.parse_args()
    mt=a.results/"physical-fk-pure-primitive-source-20261119"
    paths={'clifford':mt/'null-clifford-section-complete-fixture.json',
           'metric':mt/'null-metric-clifford-fixture.json',
           'A3_plan':mt/'strict-A3-formal-plan.bin'}
    assert sha(paths['A3_plan'])==PLAN_SHA
    cl,metric=(json.loads(paths[k].read_bytes()) for k in ('clifford','metric'))
    wire=paths['A3_plan'].read_bytes()
    lib=CDLL(str(a.library))
    results={}
    for w in a.boost:
        tags,h,q,A=templates(cl,metric,wire,w)
        print(w,'templates',len(tags),len(h),len(q),len(A),flush=True)
        s=stage(h,tags)
        q=stage(q,tags)
        A=stage(A,tags)
        fq=evaluate(lib,s+q,tags,a)
        if A==q: pot=fq
        else: pot=evaluate(lib,s+A,tags,a)
        results[w]={"H_columns":len(tags)*256,"metric_and_flat_A3_constraints":fq,
                    "metric_and_literal_A3":pot}
        print(w,fq['rank'],fq['exact'],pot['rank'],pot['exact'],flush=True)
        a.output.write_text(json.dumps({"schema":"11d-frozen-null-socle-source-preimage-v1",
                                "input_sha256":{k:sha(v) for k,v in paths.items()},
                                "boost_blocks":results},indent=2)+'\n')


if __name__=='__main__':
    main()
