#!/usr/bin/env python3
"""Test the degree-four right-supercharge presentation at zero Cartan weight."""
import argparse
from collections import defaultdict
from functools import lru_cache
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np

from stage_selected_shell_right_presentation import (
    D,N,full_two_basis,gauss,masks,plus,prepare,
)
from seal_frozen_null_right_charge_bridges import rref
from stage_frozen_Maxwell_B5_endpoint import POS,dual
from stage_frozen_Maxwell_top_intertwiners import action_basis,gamma_matrices


W=(1,)*5
ZERO=(0,)*5


def mul(a,b,p):
    # Exact FP64 integer products under a checked absolute bound.
    assert a.shape[1]==b.shape[0] and a.shape[1]*(p-1)**2<2**52
    return (a.astype(np.float64)@b.astype(np.float64)).astype(np.int64)%p


def zero_parent(p,sw,rel,pieces,previous):
    q=previous/'full-cubic'
    S={w:full_two_basis(pieces[w],sw,rel,p) for w in sorted(
        {plus(W,tuple(-c for c in s)) for s in sw}&set(pieces))}
    cols=[(a,r) for a,s in enumerate(sw) for r,y in S.get(plus(W,tuple(-c for c in s)),())]
    assert len(cols)==613
    verdict,pivots=map(json.loads,(q/'zero-parent-echelon.log').read_text().splitlines())
    rank=verdict['rank']
    assert (verdict['prime'],verdict['rows'],verdict['columns'],rank)==(p,15705,613,553)
    M=np.fromfile(q/'zero-parent-echelon.u16c',dtype='<u2').reshape(613,rank).T.astype(np.int64)
    assert len(pivots)==rank and pivots==sorted(set(pivots))
    rest=sorted(set(range(613))-set(pivots))
    B=np.zeros((613,60),dtype=np.int64);B[rest]=np.eye(60,dtype=np.int64)
    for j in range(rank-1,-1,-1):
        k=pivots[j]; assert M[j,k] and not M[j,:k].any()
        B[k]=(M[j,k+1:]@B[k+1:] * (-pow(int(M[j,k]),-1,p)))%p
    rows=np.fromfile(q/'block-000.coo',dtype='<u8',offset=16)
    t=(rows>>16).astype(np.int64); v=(rows&65535).astype(np.int64)
    assert int(np.bincount(t%15705).max())*(p-1)**2<2**62
    P=np.zeros((15705,613),dtype=np.int64)
    P[t%15705,t//15705]=v
    assert not mul(P,B,p).any()
    del P
    names=sorted({(m,b,c,a) for a,r in cols for m,b,c in r})
    key={x:j for j,x in enumerate(names)}
    ir=[];ic=[];iv=[]
    for j,(a,r) in enumerate(cols):
        for (m,b,c),v in r.items():
            ir.append(key[m,b,c,a]);ic.append(j);iv.append(v)
    U=np.zeros((len(names),613),dtype=np.int64)
    U[ir,ic]=iv
    X=mul(U,B,p);hit=np.any(X,axis=1)
    assert len(rref(X.T,p)[1])==60
    return np.array(names,dtype=np.int64)[hit],X[hit]


def root_dimension(lam):
    from fractions import Fraction as Q
    rho=(9,7,5,3,1); d=Q(1)
    z=plus(lam,rho)
    for i in range(5):
        d*=Q(z[i],rho[i])
        for j in range(i+1,5):
            d*=Q(z[i]*z[i]-z[j]*z[j],rho[i]*rho[i]-rho[j]*rho[j])
    assert d.denominator==1
    return int(d)


def char(lam):
    rho=(9,7,5,3,1)
    norm=lambda v:sum(x*x for x in v)
    al=norm(plus(rho,lam)); nl=norm(lam)
    @lru_cache(None)
    def m(w):
        if w==lam:return 1
        if any(sum(w[:k])>sum(lam[:k]) for k in range(1,6)):return 0
        if norm(w)>=nl:return 0
        denom=al-norm(plus(rho,w))
        assert denom>0
        total=0
        for a in POS:
            q=plus(w,a)
            while norm(q)<=nl:
                v=tuple(sorted(map(abs,q),reverse=True))
                total+=sum(b*c for b,c in zip(q,a,strict=True))*m(v)
                q=plus(q,a)
        assert 2*total%denom==0
        return 2*total//denom
    # Cross-check the full dimension, not only the zero coefficient.
    dim=0
    for j in product(range(-lam[0],lam[0]+1,2),repeat=5):
        dim+=m(tuple(sorted(map(abs,j),reverse=True)))
    assert dim==root_dimension(lam)
    return m(ZERO),dim


def permutation(mat,p,i):
    C=gauss(mat,p,i)
    assert np.all(np.count_nonzero(C,axis=0)==1) and np.all(np.count_nonzero(C,axis=1)==1)
    y=np.argmax(C!=0,axis=0)
    return y,C[y,np.arange(len(y))]


def stage(fixture,previous,out,p,i,sketch_rows,seed,without_q=False):
    pieces,rel,sw,_=prepare(fixture,p,i)
    A,X=zero_parent(p,sw,rel,pieces,previous)
    raw=json.loads(fixture.read_text())
    _,vw,_,_,S,V,_=action_basis(raw)
    G=gamma_matrices(raw)
    C=np.zeros((D,D),dtype=np.int64)
    for j,(k,c) in enumerate(raw['C_inverse_columns']): C[k,j]=-c
    B=dual(S)@(C.T@(C@G)@C)@dual(S).T
    rel_inv={pivot:(w,remain) for w,(pivot,remain) in rel.items()}
    pairs=list(rel_inv)
    coef=gauss(B[:,tuple(a for a,b in pairs),tuple(b for a,b in pairs)],p,i)
    v,piv=rref(np.c_[coef,np.eye(N,dtype=np.int64)],p)
    assert piv==list(range(N))
    pinv=v[:,N:]
    eta=np.diag([-1]+[1]*10)
    metric=(pinv@eta@pinv.T)%p
    pivot_id={r:t for t,r in enumerate(pairs)}
    # Both orientations of each normalized bracket pivot are accepted.
    index=lambda a,b:(min(a,b),max(a,b))
    H=np.zeros((sketch_rows,1920),dtype=np.int64)
    # Deterministic random row combinations give certified rank lower
    # bounds, not a probabilistic conclusion. The target bounds above
    # are independent of the sketch and supply the opposite inequality.
    salt=np.uint64(seed)
    def ske(keys):
        x=keys.astype(np.uint64)^salt
        with np.errstate(over='ignore'):
            x=(x^(x>>np.uint64(30)))*np.uint64(0xbf58476d1ce4e5b9)
            x=(x^(x>>np.uint64(27)))*np.uint64(0x94d049bb133111eb)
            x=x^(x>>np.uint64(31))
        return (x%sketch_rows).astype(np.int64),((x>>np.uint64(32))%(p-1)+1).astype(np.int64)
    def accum(target,keys,values):
        if not len(keys):return
        a,b=ske(np.array(keys,dtype=np.uint64))
        np.add.at(target,a,np.asarray(values)*b[:,None])
    n_transported=0
    n_central=0
    for h,signed in enumerate(sw):
        rot=np.eye(N,dtype=np.int64)
        spin=np.eye(D,dtype=np.complex128)
        for j,a in enumerate(signed):
            if a==1: # transport W to -signed, then append signed
                q=2*j+2
                rot[q,q]*=-1
                rot[0,0]*=-1
                spin=(G[0]@G[q])@spin
        J,jcoef=permutation(dual(S)@spin@S,p,i)
        L,lcoef=permutation(dual(V)@rot@V,p,i)
        E=G*np.array([-1]+[1]*10)[:,None,None]
        assert np.array_equal(spin@E,np.einsum('ab,aij->bij',rot,E)@spin)
        assert sw[J[sw.index(W)]]==tuple(-x for x in signed)
        form_map={}
        for m in set(A[:,0]):
            t=masks(int(m)); k=[int(L[x]) for x in t]
            z=(-1)**sum(k[a]>k[b] for a in range(4) for b in range(a+1,4))
            c=z*int(np.prod(lcoef[t],dtype=np.int64))%p
            form_map[int(m)]=(sum(1<<a for a in k),c)
        Z=np.array([(form_map[int(m)][0],J[b],J[c],J[d]) for m,b,c,d in A],dtype=np.int64)
        scale=np.array([form_map[int(m)][1] for m in A[:,0]],dtype=np.int64)
        Y=X*(scale*jcoef[A[:,1]]*jcoef[A[:,2]]*jcoef[A[:,3]]%p)[:,None]%p
        m,b,c,d=Z.T
        assert len(set(map(tuple,Z.tolist())))==len(Z)
        F=H[:,h*60:(h+1)*60]
        # Output is keyed by (four-form, first two charges, last unordered
        # pair). The first term is the actual last-pair symmetric sum.
        row=lambda m,a,b,l,r: ((((m*D+a)*D+b)*D+l)*D+r)
        g=row(m,b,c,np.minimum(d,h),np.maximum(d,h))
        accum(F,g,Y*(1+(d==h))[:,None])
        Q=defaultdict(lambda:np.zeros(60,dtype=np.int64))
        for n,(m0,b0,c0,d0) in enumerate(Z):
            pl=index(b0,c0)
            if pl not in rel_inv:continue
            u=pivot_id[pl]
            Q[int(m0),u,int(d0),h]+=Y[n]*(1+(b0==c0))
        # Subtract the vector coefficient read from the first pair,
        # with the same two spectator slots and the central vector moved.
        keys=[];values=[]
        for (m0,u,d0,h0),z in Q.items():
            z=z%p
            if not z.any():continue
            pl=pairs[u];_,rr=rel_inv[pl]
            for (b0,c0),a0 in [(pl,1),*rr.items()]:
                keys.append(row(m0,d0,h0,b0,c0));values.append(-a0*z)
            vl=index(d0,h0)
            if not without_q and vl in pivot_id:
                t=pivot_id[vl]
                coeff=metric[u,t]
                if coeff:
                    # Separate keys above the full ordinary equation range.
                    keys.append((1<<35)+m0);values.append(z*int(coeff)*(1+(d0==h0)))
                    n_central+=1
        accum(F,keys,values)
        np.remainder(F,p,out=F)
        n_transported+=len(Z)
    a,b=char((6,2,2,2,0)),char((6,4,0,0,0))
    assert (b[1],a[1])==(7150,15400)
    out.mkdir(parents=True,exist_ok=True)
    dest=out/'zero-target-sketch.u16c';H.T.astype('<u2').tofile(dest)
    meta=dict(schema='11d-selected-shell-right-degree-four-zero-weight-v1',prime=p,imag=i,
        fixture_sha256=sha256(fixture.read_bytes()).hexdigest(),seed=seed,sketch_rows=sketch_rows,
        columns=1920,without_explicit_shell_trace=without_q,transported_tensor_entries=n_transported,nonzero_mass_shell_routes=n_central,
        pure_target_zero_weight_multiplicities={'Maxwell':a[0],'Einstein':b[0]},
        target_zero_weight_dimension=a[0]+b[0],needed_rank=1920-a[0]-b[0],
        operand_sha256=sha256(dest.read_bytes()).hexdigest())
    (out/'stage.json').write_text(json.dumps(meta,indent=2,sort_keys=True)+'\n')
    print(meta,flush=True)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    for x in ('fixture','previous','out'):ap.add_argument(x,type=Path)
    ap.add_argument('--p',type=int,default=257);ap.add_argument('--i',type=int,default=16)
    ap.add_argument('--sketch-rows',type=int,default=3072);ap.add_argument('--seed',type=int,default=0x12345678)
    ap.add_argument('--without-q',action='store_true')
    stage(**vars(ap.parse_args()))
