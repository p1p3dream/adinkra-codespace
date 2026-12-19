#!/usr/bin/env python3
"""Stage compact exact residue matrices for actual grade-27 Cartan sectors."""
import argparse
from collections import defaultdict
from ctypes import CDLL,c_void_p,c_long,c_ulong
import hashlib
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from check_frozen_g27_Cartan_actual_canary import (
    add,eigenspaces,H3_index,input_cols,raw_expand,wedge
)
from check_frozen_g27_cartan_rank_dimensions import actual_fock,plus,nsum,ZERO
from check_frozen_null_socle_source_preimage import PLAN_SHA,templates
from verify_descendant_prolongation_certificate import sha
from solve_descendant_reduced_null_module import derivative


def dual(basis,p):
    groups=defaultdict(list)
    out=[None]*len(basis)
    for j,(_,v) in enumerate(basis):
        groups[tuple(sorted(v))].append(j)
    for ori,ns in groups.items():
        if len(ori)==1:
            j,=ns
            q,=ori
            w,v=basis[j]
            out[j]=(w,{q:pow(v[q],-1,p)})
        else:
            assert len(ori)==len(ns)==2
            i,j=ori
            l,r=ns
            w,u=basis[l]
            z,v=basis[r]
            d=pow((u[i]*v[j]-u[j]*v[i])%p,-1,p)
            out[l]=(w,{i:d*v[j]%p,j:-d*v[i]%p})
            out[r]=(z,{i:-d*u[j]%p,j:d*u[i]%p})
    for (_,functional),(j,(_,vec)) in zip(out,enumerate(basis),strict=True):
        assert sum(x*vec.get(k,0) for k,x in functional.items())%p==1
    return out


def vector_basis(p,imag):
    out=[]
    for i in range(4):
        for v in (-1,1):
            out.append((tuple(2*v if j==i else 0 for j in range(4)),
                        {2+2*i:1,3+2*i:v*imag%p}))
    out.append((ZERO,{10:1}))
    return out


def output_projections(cl,fock,p,imag,w,H,R):
    V=dual(vector_basis(p,imag),p)
    active=cl['C_inverse_columns'][:16]
    S=dual([(u,{active[d][0]:x*active[d][1]%p for d,x in v.items()}) for u,v in H],p)
    # The degree-15 missing label is a raw, ascending exterior
    # complement, rather than the covariant oriented complement.
    Rad=dual([(u,{d:x*(-1)**d%p for d,x in v.items()}) for u,v in R],p)
    forms=[]
    for triples in combinations(V,3):
        wo=nsum([q for q,z in triples])
        r={0:1}
        for _,u in triples:r=wedge(r,u,p)
        forms.append((0,wo,r))
    forms.extend((0,v,{(1<<d)|3:z for d,z in c.items()}) for v,c in V)
    for v,c in V:
        for u,s in S:
            forms.append((1,plus(v,u),{(j,l):x*y%p for j,x in c.items() for l,y in s.items()}))
    assert len(forms)==93+144
    F=defaultdict(list)
    for m,v in fock.items():F[v].append(m)
    idx=defaultdict(list)
    r=0
    for typ,u,c in forms:
        for v,rad in Rad:
            rest=tuple(x-y-z for x,y,z in zip(w,u,v,strict=True))
            for m in F.get(rest,()):
                for b,cf in c.items():
                    for a,k in rad.items():
                        idx[(typ,b,a,m)].append((r,cf*k%p))
                r+=1
    return idx,r


def form_matrix(X,idx,proj,r,p,imag):
    A=np.zeros((len(X),r),dtype=np.uint32)
    for j,(h,rad,f) in enumerate(X):
        y=raw_expand(h,rad,f,idx,p,imag)
        compact={}
        for key,x in y.items():
            for q,c in proj.get(key,()):
                add(compact,q,x*c,p)
        for k,x in compact.items():A[j,k]=x
    return np.ascontiguousarray(A.T,dtype=np.int32)


def stage_native_preflight(idx,p,imag):
    geometries=sorted({(typ,r) for terms in idx.values() for typ,r,_,_ in terms})
    assert len(geometries)==237
    geo={g:j for j,g in enumerate(geometries)}
    tri=[sum(1<<z for z in t) for t in combinations(range(16),3)]
    idx_tris=np.full(65536,-1,dtype=np.int16)
    idx_tris[tri]=np.arange(560,dtype=np.int16)
    bn=[]
    boff=[0]
    for h in range(16):
        for w in tri:
            bn.extend((geo[i,r],d,c%p) for i,r,d,c in idx.get((h,w),()))
            boff.append(len(bn))
    F=np.empty((16,256),dtype=np.uint8)
    fs=np.empty(F.shape,dtype=np.uint32)
    for d in range(16):
        for m in range(256):
            out=m^(1<<(d//2))
            x,(re,im)=derivative(d,out)
            assert x==m
            F[d,m]=out
            fs[d,m]=(re+imag*im)%p
    return geo,idx_tris,np.array(bn,dtype=np.int32),np.array(boff,dtype=np.uint32),F,fs


def native_form_matrix(X,prep,proj,r,p,library):
    geo,idx_tris,bn,boff,F,fs=prep
    inp=[]
    offsets=[0]
    focks=[]
    for h,w,f in X:
        focks.append(f)
        inp.extend((i,z,x*y%p) for i,x in h.items() for z,y in w.items() if x*y%p)
        offsets.append(len(inp))
    offsets=np.asarray(offsets,dtype=np.uint32)
    inp=np.asarray(inp,dtype=np.int32)
    focks=np.asarray(focks,dtype=np.uint8)
    def pos(key):
        i,v,a,f=key
        return ((geo[i,v]*16+a)*256+f)
    proj_off=np.zeros(237*16*256+1,dtype=np.uint32)
    pairs=[]
    for q,y in sorted(proj.items(),key=lambda x:pos(x[0])):
        proj_off[pos(q)+1]=len(y)
        pairs.extend(y)
    np.cumsum(proj_off,out=proj_off)
    pp=np.asarray(pairs,dtype=np.int32)
    out=np.zeros((len(X),r),dtype=np.uint32)
    fn=CDLL(str(library)).frozen_g27_cartan_stage
    from ctypes import c_uint32,c_int
    fn.argtypes=[c_uint32]*3+[c_void_p]*11
    fn.restype=c_int
    rc=fn(p,len(X),r,*(q.ctypes.data for q in (offsets,inp,focks,boff,bn,idx_tris,proj_off,pp,F,fs,out)))
    assert rc==0,rc
    return np.ascontiguousarray(out.T,dtype=np.int32)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('results','library','output'):
        p.add_argument(name,type=Path)
    p.add_argument('--blocks',type=int,default=16)
    p.add_argument('--prime',type=int,default=65537,choices=(65537,12289,1021,509,257))
    p.add_argument('--stage',type=Path)
    p.add_argument('--native-library',type=Path)
    p.add_argument('--skip',type=int,default=0)
    p.add_argument('--weight',nargs=4,type=int)
    p.add_argument('--stage-only',action='store_true')
    a=p.parse_args()
    base=a.results/'physical-fk-pure-primitive-source-20261119'
    geo=a.results/'physical-dual-typed-first-local-gauge-20261119'
    files={'clifford':base/'null-clifford-section-complete-fixture.json',
           'metric':base/'null-metric-clifford-fixture.json','A3_plan':base/'strict-A3-formal-plan.bin',
           'preflight':geo/'frozen-null-g27-Cartan-rank-preflight.json'}
    cl,metric=(json.loads(files[k].read_bytes()) for k in ('clifford','metric'))
    wire=files['A3_plan'].read_bytes();assert sha(files['A3_plan'])==PLAN_SHA
    W=actual_fock(cl)
    pre=json.loads(files['preflight'].read_bytes())
    targ=sorted(pre['dominant_weight_counts'],key=lambda x:x['dense_elements'])[a.skip:a.skip+a.blocks]
    if a.weight is not None:
        targ=[x for x in pre['dominant_weight_counts'] if x['doubled_weight']==a.weight]
        assert len(targ)==1
    if a.stage_only:
        assert a.stage is not None
    _,_,_,A=templates(cl,metric,wire,3,active_only=False)
    idx=H3_index(A,cl)
    prime=a.prime
    imag=next(i for i in range(1,prime) if i*i%prime==prime-1)
    prep=stage_native_preflight(idx,prime,imag) if a.native_library is not None else None
    H=eigenspaces(cl,0,prime,imag)
    R=eigenspaces(cl,16,prime,imag)
    if a.stage is not None:a.stage.mkdir(parents=True,exist_ok=True)
    lib=CDLL(str(a.library));rk=lib.frozen_socle_rank
    rk.argtypes=[c_void_p,c_long,c_long,c_ulong];rk.restype=c_long
    reports=[]
    for z in targ:
        w=tuple(z['doubled_weight'])
        X=input_cols(w,W,H,R,prime)
        assert len(X)==z['source_columns']
        Q,r=output_projections(cl,W,prime,imag,w,H,R)
        assert r>=z['target_rows']
        arr=(form_matrix(X,idx,Q,r,prime,imag) if prep is None
             else native_form_matrix(X,prep,Q,r,prime,a.native_library))
        digest=hashlib.sha256(arr.astype('<i4').tobytes()).hexdigest()
        actual=None if a.stage_only else rk(arr.ctypes.data,*arr.shape,prime)
        assert actual is None or actual<=z['target_rows'],(w,actual,z['target_rows'])
        if a.stage is not None:
            np.save(a.stage/('w-'+'_'.join(map(str,w))+'.npy'),arr,allow_pickle=False)
        out={**z,'projection_rows':r,'rank_lower_bound':actual,'residue_matrix_sha256':digest}
        reports.append(out)
        rep={'schema':'11d-frozen-grade27-compact-Cartan-residues-v1','prime':prime,
             'inputs':{k:sha(v) for k,v in files.items()},'blocks':reports}
        a.output.write_text(json.dumps(rep,indent=2)+'\n')
        print(w,actual,z['target_rows'],r,len(X),flush=True)


if __name__=='__main__':
    main()
