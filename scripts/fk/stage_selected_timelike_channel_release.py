#!/usr/bin/env python3
"""Exact Cartan blocks for a Bianchi-closed nonnull four-form after channel release."""
import argparse
from collections import Counter,defaultdict
from itertools import combinations,product
from hashlib import sha256
import json
from pathlib import Path
from math import prod
import struct

import numpy as np

from stage_frozen_Maxwell_top_intertwiners import action_basis,gamma_matrices
from stage_frozen_Maxwell_B5_endpoint import dual
from stage_selected_shell_right_presentation import choices,grouped,masks,plus,sg

N=11
D=32
EIGEN={0:32,1:21,2:12,3:5,4:0}
ZERO=(0,)*5


def sha(f):
    return sha256(f.read_bytes()).hexdigest()


def literal(fixture):
    cl=json.loads(fixture.read_text())
    sw,vw,_,_,S,V,_=action_basis(cl)
    signs=np.array([-1]+[1]*10)
    G=gamma_matrices(cl)
    C=np.zeros((D,D),dtype=np.int64)
    for j,(k,c) in enumerate(cl['C_inverse_columns']):C[k,j]=-c
    assert np.array_equal(C@C.T,np.eye(D))
    E=G*signs[:,None,None]
    gu=dual(S)@np.einsum('ab,aij->bij',V,E)@S
    assert not gu.imag.any() and np.array_equal(gu,gu.round())
    gu=gu.real.astype(np.int64)
    v=V.T@np.diag(signs)@V
    vi=v/np.sum(v*v,axis=1)[:,None]
    gw=2*np.einsum('ab,bij->aij',vi,gu)
    assert not gw.imag.any() and np.array_equal(gw,gw.round())
    gw=gw.real.astype(np.int64)
    b=-2048j*dual(S)@(C.T@(C@G[0])@C)@dual(S).T
    assert not b.imag.any() and np.array_equal(b,b.round())
    b=b.real.astype(np.int64)
    assert np.array_equal(b,b.T) and len(np.flatnonzero(b))==D
    assert all(plus(sw[x],sw[y])==ZERO and abs(b[x,y])==1 for x,y in np.argwhere(b!=0))
    return sw,vw,gu,gw,b


def mat(w,n):
    a=np.eye(n,dtype=np.int64)
    for v in w:
        assert int(np.abs(a).max())*int(np.abs(v).max())*n<2**62
        a=a@v
    return a


def projected(sw,vw,gu,gw,keep):
    out={}
    for w,cols in grouped(4,vw,sw).items():
        z=np.zeros((len(cols),len(cols)),dtype=np.int64);idx={v:j for j,v in enumerate(cols)}
        for j,(m,b) in enumerate(cols):
            for a in masks(m):
                other=m^(1<<a)
                sign=sg(m,a)
                for i in np.flatnonzero(gu[a,:,b]):
                    for k in range(N):
                        if other>>k&1:continue
                        s=sign*sg(other,k)*int(gu[a,i,b])
                        for r in np.flatnonzero(gw[k,:,i]):
                            z[idx[(other|(1<<k),int(r))],j]+=s*gw[k,r,i]
        I=np.eye(len(cols),dtype=np.int64)
        assert not mat([z-2*v*I for v in EIGEN.values()],len(cols)).any(),w
        # One matrix per retained irreducible. Each matrix differs only
        # by a nonzero integer scale from the projector.
        for k in keep:
            K=mat([z-2*v*I for u,v in EIGEN.items() if u!=k],len(cols))
            assert not (z@K-2*EIGEN[k]*K).any()
            for j,(m,a) in enumerate(cols):
                out[k,m,a]=tuple((int(t),int(K[t,j])) for t in np.flatnonzero(K[:,j]))
    return out


def fold(f):
    a=f[0];r=np.zeros((1,5),dtype=np.int8)
    for w in a:r=np.concatenate((r,r+w))
    return r


def wt_slots(sw,vw,chirality,closed):
    ids=[a for a,w in enumerate(sw) if prod(w)==chirality]
    assert len(ids)==16
    # Fock generators have the opposite weights from the coefficient
    # spinor labels appearing in the derivative tensor.
    F=fold((np.array([tuple(-x for x in sw[a]) for a in ids],dtype=np.int8),))
    assert len(F)==65536
    by=defaultdict(list)
    for j,k in enumerate(F):by[tuple(map(int,k))].append(j)
    forms=tuple(m for m in choices(4) if not closed or m&1)
    W={m:tuple(map(sum,zip(*(vw[t] for t in masks(m)),strict=True))) for m in forms}
    possible=Counter(plus(w,v) for w in () for v in ())
    for w,x in by.items():
        for v in W.values():possible[plus(w,v)]+=len(x)
    return ids,F,by,forms,W,possible


def stage(fixture,out,closed=True,chirality=1,max_columns=64,keep=(0,1,3,4)):
    sw,vw,gu,gw,B=literal(fixture)
    ids,F,by,forms,W,possible=wt_slots(sw,vw,chirality,closed)
    opp={a:sw.index(tuple(-x for x in sw[a])) for a in range(D)}
    occ={}
    for j,a in enumerate(ids):occ[a]=(j,True,1);occ[opp[a]]=(j,False,int(B[a,opp[a]]))
    assert len(occ)==32
    dominant=lambda w:w[0]>=w[1]>=w[2]>=w[3]>=abs(w[4])
    weights=sorted((n,w) for w,n in possible.items() if dominant(w) and n<=max_columns)
    print('candidate weights',len(weights),'columns',sum(n for n,_ in weights),flush=True)
    P=projected(sw,vw,gu,gw,keep)
    out.mkdir(parents=True,exist_ok=True)
    jobs=[]
    for n,w in weights:
        cols=[(m,j) for m in forms for j in by.get(tuple(x-y for x,y in zip(w,W[m])),())]
        assert len(cols)==n
        C=[]
        for m,f in cols:
            x={}
            for a,(j,create,c) in occ.items():
                if bool(f>>j&1)==create:continue
                dest=f^(1<<j)
                assert plus(plus(W[m],sw[a]),tuple(map(int,F[dest])))==w
                mult=c*sg(f,j)
                for k in keep:
                    for s,v in P[k,m,a]:
                        key=k,dest,s
                        x[key]=x.get(key,0)+mult*v
            C.append({t:v for t,v in x.items() if v})
        rows=sorted({t for x in C for t in x})
        r={k:j for j,k in enumerate(rows)}
        if rows:
            M=np.zeros((len(rows),n),dtype=np.int64)
            for j,col in enumerate(C):
                for k,v in col.items():M[r[k],j]=v
        else:M=np.zeros((0,n),dtype=np.int64)
        f=out/('block-%03d.npz'%len(jobs))
        np.savez_compressed(f,A=M,source_keys=np.asarray(cols,dtype=np.int64),
                            projected_keys=np.asarray(rows,dtype=np.int64))
        jobs.append(dict(weight=w,columns=n,rows=len(rows),operand=f.name,operand_sha256=sha(f)))
        if len(rows): assert len(rows)<100000
    (out/'stage.json').write_text(json.dumps(dict(
       schema='11d-selected-Bianchi-closed-timelike-channel-release-v1',fixture_sha256=sha(fixture),
       scope='Single timelike Fock fibre, complete indicated weight blocks, not full field closure.',
       orthogonal_basis='Weyl charge order from the pinned fixture; normalized real timelike translation bracket',
       retained=list(keep),closed=closed,chirality=chirality,jobs=jobs),sort_keys=True,indent=2)+'\n')


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('fixture','out'):a.add_argument(k,type=Path)
    a.add_argument('--open',action='store_false',dest='closed')
    a.add_argument('--chirality',type=int,choices=(-1,1),default=1)
    a.add_argument('--max-columns',type=int,default=64)
    a.add_argument('--keep',type=int,nargs='+',choices=(0,1,3,4),default=(0,1,3,4))
    stage(**vars(a.parse_args()))
