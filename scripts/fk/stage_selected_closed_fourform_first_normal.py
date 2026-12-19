#!/usr/bin/env python3
"""Exact Spin(9) four-form first-normal candidate rows from authenticated physical fields."""
import argparse
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
from math import lcm
import json
import struct
from pathlib import Path
from hashlib import sha256

import numpy as np

from verify_frozen_physical_A3_socle_head import paths,physical_fields
from evaluate_frozen_null_next_frame_potentials import action
from stage_frozen_Maxwell_top_intertwiners import gamma_matrices

TOP=65535
RNG=list(range(2,11))
M9=2047^3
MASK4=tuple(sum(1<<a for a in z) for z in combinations(range(11),4))
FORM4={q:j for j,q in enumerate(MASK4)}
ETA=(-1,)+(1,)*10
EIGEN=(32,21,12,5,0)


def sha(p):
    return sha256(p.read_bytes()).hexdigest()


def labels(m):
    return tuple(a for a in range(16) if m>>a&1)


def par(m,a):
    return (-1)**((m&((1<<a)-1)).bit_count())


def ws(a,b):
    return (-1)**sum((b&((1<<v)-1)).bit_count() for v in labels(a))


def add(d,k,v):
    v=d.get(k,0)+v
    if v:d[k]=v
    else:d.pop(k,None)


def p_wedge(A,norm):
    out={}
    for (m,r,f),z in A.items():
        for a,c in enumerate((1,-1 if norm else 1)):
            b=1<<a
            if m&b:continue
            add(out,(m|b,r,f),c*par(m,a)*z)
    return out


def stage(src,out):
    files=paths(src)
    data={k:json.loads(p.read_text()) for k,p in files.items()}
    h,A,psi=physical_fields(files,data)
    cs=[c.denominator for bank in (h,A,psi) for row in bank for v in row.values() for c in v]
    den=lcm(*cs)
    assert den<2**10
    fix=lambda z:complex(int(den*z[0]),int(den*z[1]))
    h,A,psi=[{f:{m:fix(z) for m,z in X.items()} for f,X in enumerate(bank) if X} for bank in (h,A,psi)]
    cl=data['clifford']
    G=gamma_matrices(cl).real.astype(np.int64)
    C=np.zeros((32,32),dtype=np.int64)
    for j,(i,c) in enumerate(cl['C_inverse_columns']):C[i,j]=-c
    assert np.array_equal(C@(G[0]+G[1]),2*np.diag([1]*16+[0]*16))
    assert np.array_equal(C@(G[0]-G[1]),2*np.diag([0]*16+[1]*16))
    # The spin coefficient line is C^{-1} times the raw charge.
    cinv=cl['C_inverse_columns']
    assert np.array_equal(C.T@C,np.eye(32))
    assert all(k//32+1 in RNG and k%32>=16 for row in psi.values() for k in row)
    signs={}
    for j in range(16):
        dest,x,y=action((j,))
        signs[j]=(dest,x+y*1j)
    def d(A,dq):
        result={}
        for (m,r,f),z in A.items():
            for a in range(32):
                s,c=cinv[a]
                if a<16:
                    if dq:continue
                    dst,ph=signs[a]
                    add(result,(m,s,r,int(dst[f])),z*c*(-1)**r.bit_count()*ph[f])
                else:
                    k=a-16;b=1<<k
                    if bool(r&b)!=bool(dq):continue
                    add(result,(m,s,r^b,f),z*c*par(r,k))
        return result
    A0={(m,TOP,f):z for f,mp in A.items() for m,z in mp.items()}
    F0=p_wedge(A0,False)
    d0=d(F0,False)
    d1=d(F0,True)
    for k,v in d(p_wedge(A0,True),False).items():add(d1,k,v)
    # Two-spinor exterior duals use the orthogonal radical basis.
    R={}
    for j in (2,3):
        R[j]={}
        for axes in combinations(RNG,j):
            m=sum(1<<a for a in axes)
            Q=np.eye(32,dtype=np.int64)
            for a in axes:Q=Q@G[a]
            Q=Q[16:,16:]
            assert np.array_equal(Q,-Q.T)
            R[j][m]=[(TOP^((1<<a)|(1<<b)),int(Q[a,b])*(-1)**(a+b-1))
                      for a,b in combinations(range(16),2) if Q[a,b]]
    A14H={}
    for f,row in h.items():
        for (a,b),v in row.items():
            for u,w in ([(a,b)] if a==b else [(a,b),(b,a)]):
                for m,rad in R[3].items():
                    if not m>>w&1:continue
                    q=m^(1<<w)
                    if q>>u&1:continue
                    e=par(m,w)*par(q,u)
                    for r,c in rad:add(A14H,(q|(1<<u),r,f),e*c*v)
    A14R={};A14E={}
    for f,mp in A.items():
        for m,v in mp.items():
            for j,rad in R[2].items():
                a,b=labels(j)
                for u,w,e0 in ((a,b,1),(b,a,-1)):
                    if not m>>w&1:continue
                    q=m^(1<<w)
                    if q>>u&1:continue
                    e=e0*par(m,w)*par(q,u)
                    for r,c in rad:add(A14R,(q|(1<<u),r,f),e*c*v)
            for j,rad in R[3].items():
                if m&j:continue
                q=M9^m^j
                e=ws(m,j)*ws(m|j,q)
                for r,c in rad:add(A14E,(q,r,f),e*c*v)
    A15P={}
    for f,mp in psi.items():
        for j,v in mp.items():
            b,s=divmod(j,32);b+=1
            for a in RNG:
                if a==b:continue
                k,={u for u,z in enumerate(G[a,:,s]) if z}
                assert k>=16
                e=int(G[a,k,s])*(-1 if a>b else 1)*(-1)**(k-16)
                m=(1<<a)|(1<<b)
                r=TOP^(1<<(k-16))
                add(A15P,(m|1,r,f),e*v)
                add(A15P,(m|2,r,f),-e*v)
    srcs=[A14H,A14R,A14E,A15P]
    assert all(srcs)
    derivative=[d0,d1,*[d(p_wedge(A0,False),False) for A0 in srcs]]
    out.mkdir(parents=True,exist_ok=True)
    for k,x in enumerate(derivative):
        q=out/f'derivative-{k}.bin'
        with q.open('wb') as f:
            f.write(struct.pack('<8sI',b'FKNRD101',len(x)))
            for (m,s,r,w),v in sorted(x.items()):
                assert (v.real,v.imag)==(int(v.real),int(v.imag))
                f.write(struct.pack('<4i',FORM4[m]*32+s,r*256+w,int(v.real),int(v.imag)))
    # Build the real Cartesian 4-form WT bank with both lower Lorentz
    # time signs, W as insertion and T as contraction.
    def wt(col):
        m,s=divmod(col,32);m=MASK4[m];out={}
        for a in labels(m):
            v,=np.flatnonzero(G[a,:,s])
            b=m^(1<<a)
            f=int(G[a,v,s])*par(m,a)
            for c in range(11):
                if b>>c&1:continue
                w,=np.flatnonzero(G[c,:,v])
                coef=int(G[c,w,v])*f*par(b,c)*ETA[c]
                add(out,FORM4[b|(1<<c)]*32+int(w),coef)
        return out
    B=[wt(j) for j in range(330*32)]
    off=[0];pairs=[]
    for col in B:
        pairs.extend(col.items());off.append(len(pairs))
    bank=out/'WT.bin'
    with bank.open('wb') as f:
        f.write(struct.pack('<8sII',b'FKNWT101',len(B),len(pairs)))
        np.array(off,dtype='<u4').tofile(f)
        np.array(pairs,dtype='<i4').tofile(f)
    D0={
        'schema':'11d-Bianchi-closed-first-normal-selected-G4-stage-v1',
        'conventions':'t=(p1-p0)/(-2), p(t)=(1+t,1-t), q=-4t; active charge square 1, radical square t',
        'labels':['physical-shell','first-normal-forcing','H44-radical-three-form','A84-radical-two-form',
                  'A84-radical-three-form-epsilon','longitudinal-Psi128-radical-spinor'],
        'exact_common_physical_scale':den,
        'source_input_sizes':[len(g) for g in [A0,*srcs]],
        'input_hashes':{k:sha(p) for k,p in files.items()},
        'derivative_sizes':list(map(len,derivative)),
        'outputs':{f.name:sha(f) for f in out.glob('*.bin')},
    }
    (out/'stage.json').write_text(json.dumps(D0,sort_keys=True,indent=2)+'\n')
    print(D0,flush=True)


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('src','out'):a.add_argument(k,type=Path)
    stage(**vars(a.parse_args()))
