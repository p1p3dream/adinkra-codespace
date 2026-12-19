#!/usr/bin/env python3
"""Test grade-27 matter packets with only radical derivatives, at fixed metric."""
import argparse
from collections import defaultdict
from ctypes import CDLL,c_void_p,c_long,c_ulong
from functools import lru_cache
import hashlib
from itertools import combinations
import json
from pathlib import Path
import struct

import numpy as np

from check_frozen_flat_a3_injectivity import accum,axpy
from check_frozen_g27_metric_triangular import tag_combinations
from check_frozen_g29_metric_triangular import metric_head
from check_frozen_null_socle_source_preimage import PLAN_SHA,canonical,get_chart
from check_frozen_null_source_high_grades import FORMS,TRANS
from lift_frozen_flat_a3_radical_rank import verify_lifts
from probe_frozen_null_next_frame_hook import exact_raw_metric_columns
from verify_descendant_prolongation_certificate import sha
from verify_frozen_physical_A3_socle_head import gamma_word


def radical_A3(cl,wire,chart):
    ci=cl['C_inverse_columns']
    g=cl['gamma_columns']
    by=[[] for _ in range(11)]
    for i,(_,v) in enumerate(chart):
        for a,s,c in v:
            by[a].append((i,s,c))

    @lru_cache(None)
    def gc(m,s):
        d,c=ci[s]
        t,sg=gamma_word(g,tuple(a for a in range(11) if m>>a&1),d)
        return t,-c*sg*(-1 if m&1 else 1)

    r=defaultdict(dict)
    for m,knd,k,l,v,_,coef in struct.iter_unpack('<7i',wire[12:]):
        if knd!=0:
            continue
        for j,s,x in by[v]:
            f,z=gc(l,s)
            if f<16:
                continue
            for e in range(16,32):
                q,y=gc(k,e)
                if q<16 or len({q,e,f})<3:
                    continue
                w,sg=canonical((q,e,f))
                accum(r[m],(j,w>>16),2*coef*x*y*z*sg)
    return {k:v for k,v in r.items() if v}


def row_tag(terms,tags):
    t,={tags[x]^xor_bits(mask) for x,mask in terms}
    return t


def xor_bits(mask):
    x=0
    while mask:
        bit=mask&-mask
        x^=bit.bit_length()-1
        mask^=bit
    return x


def prepare_banks(low_rows,high_rows,tags,missing_input,d1,d2,with_keys=False):
    Pin=tag_combinations(missing_input)
    low=tag_combinations(missing_input-d1)
    high=tag_combinations(missing_input-d2)
    banks=[(i,ordinal,missing,tag^w,terms) for rows,buckets,num,i in
           ((low_rows,low,d1,0),(high_rows,high,d2,1))
           for ordinal,terms in enumerate(rows)
           for tag in (row_tag(terms,tags),)
           for missing,w in buckets]
    for t in range(16):
        cs=[(h,w) for h,tag in enumerate(tags) for w,q in Pin if t==tag^q]
        ci={v:i for i,v in enumerate(cs)}
        keep=[(i,ordinal,k,z) for i,ordinal,k,q,z in banks if q==t]
        nlow=sum(i==0 for i,_,_,_ in keep)
        m=np.zeros((len(keep),len(cs)),dtype=np.int32)
        for n,(i,_,omitted,x) in enumerate(keep):
            for (h,rad),coef in x.items():
                if rad&omitted:
                    continue
                src=rad|omitted
                a=ci[h,src]
                e=sum(j-(omitted&((1<<j)-1)).bit_count()
                      for j in range(16) if rad>>j&1)
                assert not m[n,a]
                m[n,a]=coef*(-1)**e
        if with_keys:
            yield t,nlow,m,[(i,j,k) for i,j,k,_ in keep],cs
        else:
            yield t,nlow,m


def estimate(lib,samples,lifts):
    rk=lib.frozen_socle_rank
    rk.argtypes=[c_void_p,c_long,c_long,c_ulong];rk.restype=c_long
    ns=lib.frozen_socle_left_nullspace
    ns.argtypes=[c_void_p,c_long,c_long,c_ulong,c_void_p,c_long];ns.restype=c_long
    info=[]
    for t,split,m in samples:
        nsr,nsc=m.shape
        def rank(q):
            return [rk(q.ctypes.data,*q.shape,z) if q.shape[0] else 0 for z in (65537,131071)]
        lo=rank(m[:split])
        hi=rank(m)
        assert lo[0]==lo[1] and hi[0]==hi[1]
        proof={
            'xor':t,'metric_rows':split,'all_rows':nsr,'cols':nsc,
            'metric_ranks':lo,'all_ranks':hi,
            'sha256_int32':hashlib.sha256(m.astype('<i4').tobytes()).hexdigest()
        }
        if lifts and hi[0]<min(nsr,nsc):
            n=np.ascontiguousarray(m.T) if nsc<nsr else m
            for p in (2147483647,2305843009213693951):
                try:
                    cert=verify_lifts(n,ns,hi[0],p)
                except ValueError:
                    continue
                break
            else:
                raise ValueError(('exact kernel lift needed',t,nsr,nsc))
            proof["lift"]={"prime":p,"side":"right" if nsc<nsr else "left",**cert}
        info.append(proof)
    r0=sum(z['metric_ranks'][0] for z in info)
    r1=sum(z['all_ranks'][0] for z in info)
    return {"metric_rank":r0,"rank":r1,"certified_exact":all(
               z['all_ranks'][0]==min(z['all_rows'],z['cols']) or "lift" in z for z in info),
            "metric_rank_exact":all(z['metric_ranks'][0]==z['metric_rows'] for z in info),
            "rows":sum(z['all_rows'] for z in info),"columns":sum(z['cols'] for z in info),
            "conditioned_matter_rank_lower_bound":r1-r0,
            "blocks":info}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('results','library','output'):
        p.add_argument(k,type=Path)
    p.add_argument('--lifts',action='store_true')
    a=p.parse_args()
    mt=a.results/'physical-fk-pure-primitive-source-20261119'
    paths={'clifford':mt/'null-clifford-section-complete-fixture.json',
           'metric':mt/'null-metric-clifford-fixture.json','A3':mt/'strict-A3-formal-plan.bin'}
    cl,m=(json.loads(paths[k].read_bytes()) for k in ('clifford','metric'))
    wire=paths['A3'].read_bytes();assert sha(paths['A3'])==PLAN_SHA
    ix={tuple(x):j for j,x in enumerate(m['h_component_labels'])}
    lib=CDLL(str(a.library))
    H1=get_chart(cl,1)
    h1=metric_head(cl,list(exact_raw_metric_columns(cl,m)),1)
    Ms=[{(j,q>>16):v for (j,q),v in h1[ix[x]].items() if q>>16} for x in FORMS]
    a1=radical_A3(cl,wire,H1)
    N=[]
    for j,k in combinations(TRANS,2):
        ms=(1<<j)|(1<<k)
        z=axpy(dict(a1.get(ms|2,{})),a1.get(ms|1,{}),-1)
        assert z
        N.append(z)
    assert all(m&3 in (1,2) for m in a1)
    print("Checking transverse metric and top n-wedge C",flush=True)
    one=estimate(lib,prepare_banks(Ms,N,[t&15 for t,_ in H1],3,1,3),a.lifts)
    print({k:v for k,v in one.items() if k!='blocks'},flush=True)
    H3=get_chart(cl,3)
    a3=radical_A3(cl,wire,H3)
    assert len(a3)==93 and all(m&3 in (0,3) for m in a3)
    three=estimate(lib,prepare_banks([],list(a3.values()),[t&15 for t,_ in H3],4,1,3),a.lifts)
    print({k:v for k,v in three.items() if k!='blocks'},flush=True)
    out={"schema":"11d-frozen-null-grade27-matter-radical-packets-v1",
         "inputs":{k:sha(x) for k,x in paths.items()},
         "Hplus1_radical13_transverse_metric_and_n_wedge_C":one,
         "Hplus3_radical12_T_and_b":three}
    a.output.write_text(json.dumps(out,indent=2)+'\n')


if __name__=='__main__':
    main()
