#!/usr/bin/env python3
"""Stage sparse grade-27 metric and literal A3 Cartan sectors for CUDA rank."""

import argparse
from collections import Counter,defaultdict
from ctypes import CDLL,c_long,c_ulong,c_void_p
from hashlib import sha256
from itertools import combinations,combinations_with_replacement
import json
from pathlib import Path
import struct

import numpy as np

from check_frozen_flat_a3_injectivity import axpy
from check_frozen_g27_Cartan_actual_canary import add,eigenspaces,target_cartan_action,wedge
from check_frozen_g27_cartan_rank_dimensions import V,S,ZERO,actual_fock,exterior,orbit,plus,prodchar,symmetric
from check_frozen_null_socle_source_preimage import PLAN_SHA,templates
from check_frozen_null_source_high_grades import FORMS,TRANS
from stage_frozen_g27_cartan_augment import (RADNUM,H1_coords,exact_top_pivots,independent,native,prepare,
                                            source_cols,verify_joined_weight)
from stage_frozen_g27_compact_Cartan_blocks import dual,vector_basis

MISSING=(1,2,2,0)


def actual_rows(A,h,metric,p,boost):
    rows={(0,k):terms for k,terms in A.items() if k&3 in (0,3)}
    half=pow(2,-1,p)
    for i,j in combinations(TRANS,2):
        k=(1<<i)|(1<<j)
        a,b=(A.get(k|z,{}) for z in (2,1))
        delta=axpy(dict(a),b,-1)
        mid=axpy(dict(a),b)
        assert mid and bool(delta)==(boost==1)
        if delta: rows[3,k]=delta
        rows[1,k]={r:v*half%p for r,v in mid.items() if v%p}
    metric_rows={tuple(metric['h_component_labels'][k]):q for k,q in h.items()}
    def H(i,j):
        return metric_rows.get((i,j),{})
    # These exact source packets cannot change the two earlier metric weights.
    assert all(not axpy(dict(H(0,j)),H(1,j),-1) for j in TRANS)
    assert not axpy(axpy(dict(H(0,0)),H(0,1),-2),H(1,1))
    if boost==1:
        rows.update({(2,v):metric_rows[v] for v in FORMS})
    else:
        assert all(not metric_rows.get(v) for v in FORMS)
    expected=4 if boost==3 else 3
    assert all((mask>>16).bit_count()==expected-MISSING[typ]
               for (typ,key),v in rows.items() for h,mask in v)
    return rows


def project_ready(geo,proj):
    ids={g:j for j,g in enumerate(geo)}
    missing=np.asarray([MISSING[k] for k,r in geo],dtype=np.uint8)
    base=[0]
    for d in missing:base.append(base[-1]+(1,17,137)[d]*256)
    offsets=np.zeros(base[-1]+1,dtype=np.uint32)
    def loc(q):
        typ,k,rad,f=q
        return base[ids[typ,k]]+RADNUM[rad]*256+f
    pairs=[]
    for k,v in sorted(proj.items(),key=lambda q:loc(q[0])):
        offsets[1+loc(k)]=len(v)
        pairs.extend(v)
    np.cumsum(offsets,out=offsets)
    return missing,np.asarray(base[:-1],dtype=np.uint32),offsets,np.asarray(pairs,dtype=np.int32)


def symbols(Vd,Rd,p):
    out=[]
    def forms(mode,k,key):
        for seq in combinations(Vd,k):
            c={0:1}; w=ZERO
            for u,v in seq:
                c=wedge(c,v,p);w=plus(w,u)
            out.append((mode,w,{m|key:a for m,a in c.items()}))
    forms(0,3,0)
    forms(0,1,3)
    forms(1,2,0)
    forms(3,2,0)
    for (a,vd),(b,wd) in combinations_with_replacement(Vd,2):
        v={}
        for i,x in vd.items():
            for j,y in wd.items():add(v,tuple(sorted((i,j))),x*y,p)
        out.append((2,plus(a,b),v))
    rad=[[(ZERO,{0:1})],[(w,{1<<j:c*(-1)**j%p for j,c in v.items()}) for w,v in Rd],[]]
    for (a,u),(b,v) in combinations(Rd,2):
        c={}
        for i,x in u.items():
            for j,y in v.items():
                if i!=j:add(c,(1<<i)|(1<<j),x*y*(-1)**(int(i>j)+i+j),p)
        rad[2].append((plus(a,b),c))
    assert [len(x) for x in rad]==[1,16,120]
    return [(mode,plus(w,rw),f,rr) for mode,w,f in out for rw,rr in rad[MISSING[mode]]]


def project(w,symbol,fibres,p):
    out=defaultdict(list); rows=0; top=0
    for mode,tag,form,rad in symbol:
        z=tuple(a-b for a,b in zip(w,tag,strict=True))
        for f in fibres.get(z,()):
            for a,x in form.items():
                for v,y in rad.items():out[mode,a,v,f].append((rows,x*y%p))
            rows+=1
            top+=int(mode>=2)
    return out,rows,top


def sparse_save(path,panels,m):
    tmp=path.with_suffix('.tmp')
    with tmp.open('wb') as s:
        s.write(struct.pack('<8sQ',b'FKRCOO01',0))
        n=off=0
        for data in panels:
            for i in range(0,len(data),512):
                p=data[i:i+512].reshape(-1)
                k=np.flatnonzero(p)
                z=((k.astype(np.uint64)+(off+i)*m)<<16)|p[k].astype(np.uint64)
                s.write(z.astype('<u8',copy=False).tobytes())
                n+=len(k)
            off+=len(data)
        s.seek(8);s.write(struct.pack('<Q',n))
    tmp.replace(path)
    return n,sha256(path.read_bytes()).hexdigest()


def main():
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('results','native','top_pivots','stage','manifest'):
        a.add_argument(k,type=Path)
    a.add_argument('--limit',type=int)
    a.add_argument('--weight',nargs=4,type=int)
    a.add_argument('--extra',type=int,default=1536)
    a=a.parse_args()
    p=257; imag=16
    base=a.results/'physical-fk-pure-primitive-source-20261119'
    paths=dict(clifford=base/'null-clifford-section-complete-fixture.json',
               metric=base/'null-metric-clifford-fixture.json',plan=base/'strict-A3-formal-plan.bin')
    cl,M=(json.loads(paths[k].read_text()) for k in ('clifford','metric'))
    dig={k:sha256(v.read_bytes()).hexdigest() for k,v in paths.items()}
    assert dig['plan']==PLAN_SHA
    H=eigenspaces(cl,0,p,imag);R=eigenspaces(cl,16,p,imag)
    h1=H1_coords(cl,H,p,imag)
    action=target_cartan_action(cl)
    wF=actual_fock(cl); F=Counter(wF.values())
    fibre=defaultdict(list)
    for f,v in wF.items():fibre[v].append(f)
    VV=Counter(V); SS=Counter(S)
    cap=prodchar(prodchar(symmetric(V,2)+exterior(V,2),exterior(S,2))+
                 prodchar(exterior(V,3)+VV,SS)+exterior(V,2),F)
    assert cap.total()==11244*256
    C1=prodchar(prodchar(prodchar(VV,SS),exterior(S,3)),F)
    C3=prodchar(prodchar(SS,exterior(S,4)),F)
    symbol=symbols(dual(vector_basis(p,imag),p),dual(R,p),p)
    assert len(symbol)*256==cap.total()
    targets=sorted((w for w in cap if w[0]>=w[1]>=w[2]>=w[3]>=0),key=lambda w:cap[w]*(C1[w]+C3[w]))
    assert sum(cap[w]*len(orbit(w)) for w in targets)==cap.total()
    print('actual literal Weyl orbits',len(targets),'top retained rows',cap.total(),flush=True)
    if a.weight is not None:targets=[w for w in targets if w==tuple(a.weight)]
    assert targets
    rows=[]
    for v in (1,3):
        _,metric,_,A=templates(cl,M,paths['plan'].read_bytes(),v,active_only=False)
        rows.append(actual_rows(A,metric,M,p,v))
    geo=sorted(set(rows[0])|set(rows[1]));assert len(geo)==210
    banks=[prepare(x,geo,p,imag) for x in rows]
    top=prepare({k:r for k,r in rows[0].items() if k[0]>=2},geo,p,imag)
    sym=CDLL(str(a.top_pivots)).frozen_g27_metric_pivots
    sym.argtypes=[c_void_p,c_long,c_long,c_ulong,c_void_p];sym.restype=c_long
    cached={}; a.stage.mkdir(parents=True,exist_ok=True); blocks=[]
    for w in targets[:a.limit]:
        P,m,head=project(w,symbol,fibre,p)
        assert m==cap[w]
        X,Y=source_cols(w,wF,h1,R,p,3),source_cols(w,wF,H,R,p,4)
        assert (len(X),len(Y))==(C1[w],C3[w])
        s1=exact_top_pivots(X,P,top,geo,wF,w,head,p,a.native,sym,cached) if head else []
        rest=np.setdiff1d(np.arange(len(X)),s1,assume_unique=True)
        rng=np.random.default_rng(83374)
        s1=sorted(s1+rng.choice(rest,min(len(rest),max(a.extra,m-head-len(Y))),replace=False).tolist())
        # Keep the complete H+3 block, which is much smaller than all H+1 columns.
        Y0=[X[i] for i in s1]
        Q=project_ready(geo,P)
        data=[native(sel,B,Q,m,p,d,a.native) for sel,B,d in ((Y0,banks[0],3),(Y,banks[1],4))]
        checked=0
        for sel,mat,r in zip((Y0,Y),data,rows,strict=True):
            for j in rng.choice(len(sel),min(len(sel),6),replace=False):
                raw,v=independent(sel[int(j)],r,P,p,imag)
                assert v=={int(i):int(mat[j,i]) for i in np.flatnonzero(mat[j])}
                verify_joined_weight({(3 if k==1 else k,h,rad,f):v for (k,h,rad,f),v in raw.items()},w,action,wF,p,imag)
                checked+=bool(raw)
        f=a.stage/('w-'+'_'.join(map(str,w))+'.coo')
        nnz,ch=sparse_save(f,data,m)
        blocks.append(dict(doubled_weight=w,target_rows=m,projection_rows=m,source_columns=len(Y0)+len(Y),
                           exact_preceding_metric_and_C_prime_rows=head,orbit=len(orbit(w)),
                           H1_subset=len(Y0),H3_complete_columns=len(Y),independent_nonzero_canaries=checked,
                           residue_matrix_sha256=ch,rank_lower_bound=None,wire_format='FKRCOO01',nonzero_cells=nnz))
        rec=dict(schema='11d-grade27-literal-A3-and-metric-Cartan-v1',prime=p,inputs=dig,blocks=blocks,
                 all_target_occupied_Weyl_orbit_count=len([w for w in cap if w[0]>=w[1]>=w[2]>=w[3]>=0]))
        tmp=a.manifest.with_suffix('.tmp');tmp.write_text(json.dumps(rec,indent=2)+'\n');tmp.replace(a.manifest)
        print(w,m,len(Y0),len(Y),nnz,flush=True)


if __name__=='__main__':
    main()
