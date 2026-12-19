#!/usr/bin/env python3
"""Exact B4 extremal-projector calibration on the actual frozen null factors."""
import argparse
from collections import Counter
from itertools import combinations
import json
from math import prod
from pathlib import Path

import numpy as np

from check_frozen_flat_a3_injectivity import signed_comp
from check_frozen_g27_Cartan_actual_canary import eigenspaces
from check_frozen_g27_cartan_rank_dimensions import actual_fock,plus,ZERO
from classify_frozen_g27_cartan_deficit import RHO,DENOM,action as weyl,dimension
from evaluate_frozen_null_next_frame_potentials import action as clifford_action
from stage_frozen_g27_compact_Cartan_blocks import dual,vector_basis
from verify_descendant_prolongation_certificate import sha

SIM=((2,-2,0,0),(0,2,-2,0),(0,0,2,-2),(0,0,0,2))


def positive(w):
    return next(x>0 for x in w if x)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def coroot(w,alpha):
    n=dot(w,alpha); d=dot(alpha,alpha)
    assert 2*n%d==0
    return 2*n//d


def root_order():
    cur=list(range(4)); signs=[1]*4
    out=[]
    while True:
        for j,a in enumerate(SIM):
            z=tuple(a[cur[i]]*signs[i] for i in range(4))
            if positive(z):
                out.append(z)
                if j==3:
                    i=cur.index(j); signs[i]*=-1
                else:
                    i,k=cur.index(j),cur.index(j+1)
                    cur[i],cur[k]=cur[k],cur[i]
                break
        else:break
    assert len(set(out))==len(out)==16
    position={a:j for j,a in enumerate(out)}
    for a,b in combinations(out,2):
        z=plus(a,b)
        if z in position:assert position[a]<position[z]<position[b]
    return out


POS=root_order()


def root_pairs(vbasis,imag,p):
    V={w:np.array([z.get(a,0) for a in range(2,11)],dtype=np.int64) for w,z in vbasis}
    def mat(x,y):
        X,Y=V[x],V[y]
        return (X[:,None]*Y[None,:]-Y[:,None]*X[None,:])%p
    invI=pow(imag,-1,p)
    result=[]
    for a in POS:
        parts=[tuple(t if i==j else 0 for i in range(4)) for j,t in enumerate(a) if t]
        if len(parts)==1:parts.append(ZERO)
        u,v=parts
        E=mat(u,v)
        F0=mat(tuple(-t for t in u),tuple(-t for t in v))
        cf=(E@F0-F0@E)%p
        h=np.zeros_like(E)
        for j,t in enumerate(a):
            if t:
                val=t*4*invI*pow(dot(a,a),-1,p)%p
                h[2*j,2*j+1]=val
                h[2*j+1,2*j]=-val%p
        ij=tuple(np.argwhere(cf)[0])
        scale=int(h[ij])*pow(int(cf[ij]),-1,p)%p
        assert np.array_equal((cf*scale)%p,h)
        result.append((E,F0*scale%p))
    return result


def matrices(cl,prime):
    p=prime
    imag=next(i for i in range(1,p) if i*i%p==p-1)
    vb=vector_basis(p,imag)
    vb0=[(w,{j-2:x for j,x in v.items()}) for w,v in vb]
    raw_spin=[eigenspaces(cl,i,p,imag) for i in (0,16)]
    ff=actual_fock(cl)
    weights=[list(w for w,v in vb0)]+[list(w for w,v in x) for x in raw_spin]+[list(ff.values())]
    coordinates=[vb0,*raw_spin]
    n=[9,16,16]
    def matrix(basis,N):
        X=np.zeros((N,N),dtype=np.int64)
        for j,(_,r) in enumerate(basis):
            for i,x in r.items():X[i,j]=x
        return X
    X=[matrix(b,k) for b,k in zip(coordinates,n,strict=True)]
    L=[matrix(dual(b,p),k).T for b,k in zip(coordinates,n,strict=True)]
    assert all(np.array_equal(x@y%p,np.eye(len(x),dtype=np.int64)) for x,y in zip(L,X,strict=True))
    u={}
    gam=cl['gamma_columns']
    # J^v_{ab}=2(E_ab-E_ba), J^s_{ab}=gamma_a gamma_b.
    for i,j in combinations(range(9),2):
        G=signed_comp(gam[i+2],gam[j+2])
        S=[]
        for lower in (0,16):
            cb=cl['C_inverse_columns'][lower:lower+16]
            cb_inv={s:(r,c) for r,(s,c) in enumerate(cb)}
            Q=np.zeros((16,16),dtype=np.int64)
            for b,(t,c) in enumerate(cb):
                g,z=G[t]
                a,k=cb_inv[g]
                Q[a,b]=z*k*c
            assert np.array_equal(Q,-Q.T)
            S.append(Q)
        F=np.zeros((256,256),dtype=np.int64)
        for a,b in np.argwhere(S[0]!=0):
            dest,real,im=clifford_action((int(a),int(b)))
            F[dest,np.arange(256)]+=int(S[0][a,b])*(real+imag*im)
        F=F*pow(4,-1,p)%p
        u[i,j]=[*S,F]
    blocks=[]
    for a,(E,F) in zip(POS,root_pairs(vb,imag,p),strict=True):
        values=[]
        for V in (E,F):
            r=[V,np.zeros((16,16),dtype=np.int64),np.zeros((16,16),dtype=np.int64),
               np.zeros((256,256),dtype=np.int64)]
            for i,j in u:
                v=int(V[i,j])*pow(2,-1,p)%p
                if v:
                    for q,t in zip(r[1:],u[i,j],strict=True): q+=v*t
            values.append([L[k]@q@X[k]%p if k<3 else q%p for k,q in enumerate(r)])
        blocks.append(values)
    result=[(wt,[(e[i],f[i]) for e,f in blocks]) for i,wt in enumerate(weights)]
    for W,ef in result:
        for a,(e,f) in zip(POS,ef,strict=True):
            for y,x in np.argwhere(e):assert W[y]==plus(W[x],a)
            for y,x in np.argwhere(f):assert W[y]==plus(W[x],tuple(-v for v in a))
            assert np.array_equal((e@f-f@e)%p,np.diag([coroot(w,a)%p for w in W]))
    return result


def tensor(A,B,p):
    w,a=A;z,b=B
    ia=np.eye(len(w),dtype=np.int64); ib=np.eye(len(z),dtype=np.int64)
    return ([plus(x,y) for x in w for y in z],
            [tuple((np.kron(q,ib)+np.kron(ia,r))%p for q,r in zip(x,y,strict=True))
             for x,y in zip(a,b,strict=True)])


def projector(w,ids,roots,weight_lookup,p):
    r=np.eye(len(ids),dtype=np.int64)
    denom_max=1
    for a,(e,f) in reversed(list(zip(POS,roots,strict=True))):
        denom=1
        results=r.copy()
        y=r; i=0; prev=ids
        shift=coroot(w,a)+coroot(RHO,a)
        while True:
            i+=1
            wt=plus(w,tuple(i*v for v in a))
            which=weight_lookup.get(wt,[])
            if not which:break
            y=e[np.ix_(which,prev)]@y%p
            if not y.any():break
            denom_max=max(denom_max,shift+i,i)
            denom=denom*i*(shift+i)%p
            assert denom
            z=y; old=which
            for k in reversed(range(i)):
                dst=weight_lookup[plus(w,tuple(k*v for v in a))]
                z=f[np.ix_(dst,old)]@z%p
                old=dst
            assert old==ids
            results=(results+(-1)**i*pow(denom,-1,p)*z)%p
            prev=which
        r=results
    return r,denom_max


def hw_mults(char):
    ret={}
    for w in char:
        if not w[0]>=w[1]>=w[2]>=w[3]>=0:continue
        value=sum(s*char[plus(plus(w,RHO),tuple(-x for x in weyl(RHO,u,ss)))]
                  for u,ss,s in DENOM)
        if value:
            assert value>0
            ret[w]=value
    assert sum(dimension(w)*v for w,v in ret.items())==char.total()
    return ret


def calibrate(name,W,roots,p):
    positions={}
    for k,w in enumerate(W):positions.setdefault(w,[]).append(k)
    expected=hw_mults(Counter(W))
    measured={}
    denom=0
    for w,L in positions.items():
        if not w[0]>=w[1]>=w[2]>=w[3]>=0:continue
        P,m=projector(w,L,roots,positions,p)
        denom=max(denom,m)
        assert np.array_equal(P@P%p,P),(name,w)
        for a in SIM:
            e=roots[POS.index(a)][0]
            assert not (e[:,L]@P%p).any(),(name,w,a)
        # Idempotent gives rank equal to trace here since weight dimension<p.
        assert len(L)<p
        r=int(np.trace(P))%p
        assert r==expected.get(w,0),(name,w,r,expected.get(w,0))
        if r:measured[str(w)]=r
    return {'factor':name,'dimension':len(W),'nonzero_highest_weight_multiplicities':measured,
            'largest_denominator_factor':denom,'all_dominant_projectors_idempotent':True,
            'all_simple_raise_residuals_zero':True}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('clifford',type=Path);ap.add_argument('output',type=Path)
    a=ap.parse_args()
    cl=json.loads(a.clifford.read_bytes())
    rep=[]
    for p in (257,509):
        factors=matrices(cl,p)
        full=factors+[tensor(factors[0],factors[1],p)]
        items=[calibrate(name,*X,p) for name,X in zip(('vector','active_spinor','radical_spinor','Fock','vector_spinor'),full,strict=True)]
        rep.append({'prime':p,'factors':items})
        print(p,[(z['factor'],len(z['nonzero_highest_weight_multiplicities'])) for z in items],flush=True)
    a.output.write_text(json.dumps({'schema':'11d-null-Spin9-exact-extremal-projector-calibration-v1',
         'input_sha256':sha(a.clifford),'positive_convex_root_order':POS,'checks':rep},indent=2)+'\n')


if __name__=='__main__':
    main()
