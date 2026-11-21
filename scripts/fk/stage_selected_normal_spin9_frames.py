#!/usr/bin/env python3
"""Build exact Spin(9) highest frames for the finite physical four-form normal test."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from functools import lru_cache
from hashlib import sha256
import json
from math import gcd, lcm, prod
from pathlib import Path

import numpy as np

from evaluate_frozen_null_next_frame_potentials import action
from seal_frozen_null_right_charge_bridges import rref
from stage_frozen_Maxwell_top_intertwiners import gamma_matrices
from stage_frozen_Maxwell_B5_endpoint import dual
from verify_frozen_physical_A3_socle_head import paths,physical_fields

ZERO=(0,)*4
SIM=tuple(tuple(2 if i==j else -2 if i==j+1 else 0 for i in range(4)) for j in range(4))
P=65537
GI=256


def plus(w,v):return tuple(a+b for a,b in zip(w,v,strict=True))
def neg(w):return tuple(-a for a in w)
def sh(f):return sha256(f.read_bytes()).hexdigest()
def add(x,k,v):
    v=x.get(k,0)+v
    if v:x[k]=v
    else:x.pop(k,None)


def normalize(x):
    assert np.array_equal(x,x.round())
    assert np.max(np.abs(x.real)+np.abs(x.imag),initial=0)<2**49
    u=x.real.astype(np.int64);v=x.imag.astype(np.int64)
    d=gcd(*map(int,np.r_[u,v]))
    if d:
        u//=d;v//=d
    return u+1j*v


def mod(x):
    assert np.array_equal(x,x.round())
    return (x.real.astype(np.int64)+GI*x.imag.astype(np.int64))%P


def apply(E,x,scale):
    u=scale*(E@x)
    assert np.array_equal(u,u.round())
    return normalize(u)


def coords(B,y):
    # Real rational coordinates in Chevalley lowering-word bases.
    C=np.column_stack(B)
    b=np.r_[C.real,C.imag].astype(np.int64)
    q=[Q(float(v)) for v in np.r_[y.real,y.imag]]
    n=len(B)
    rows={}
    for j,key in enumerate(b):
        x=list(map(Q,key))+[q[j]]
        for k,v in sorted(rows.items()):
            if x[k]:x=[a-x[k]*c for a,c in zip(x,v,strict=True)]
        where=next((k for k in range(n) if x[k]),None)
        if where is None:
            assert not x[-1]
            continue
        rows[where]=[v/x[where] for v in x]
    assert len(rows)==n
    z=[Q(0)]*n
    for j in sorted(rows,reverse=True):z[j]=rows[j][-1]-sum(x*y for x,y in zip(rows[j][:n],z,strict=True))
    return z


def spin_and_roots(cl):
    G=gamma_matrices(cl)
    V=np.zeros((9,9),dtype=np.complex128);V[8,0]=1
    cart=[];vw=[ZERO]
    for j in range(4):
        a,b=2*j,2*j+1
        V[a,2*j+1:2*j+3]=1
        V[b,2*j+1:2*j+3]=(-1j,1j)
        cart.append(1j*G[a+2]@G[b+2])
        vw.extend(tuple(z if j==i else 0 for i in range(4)) for z in (2,-2))
    iso=V.T@G[2:].reshape(9,-1)
    iso=iso.reshape(9,32,32)
    sw=tuple(product((-1,1),repeat=4))
    S=np.zeros((16,16),dtype=np.complex128)
    W=[x[16:,16:] for x in cart]
    vac=np.eye(16,dtype=np.complex128)
    for t in W:vac=(np.eye(16)-t)@vac
    z=vac[:,int(np.flatnonzero(np.any(vac,axis=0))[0])]
    for j,w in enumerate(sw):
        y=z.copy()
        for a,b in enumerate(w):
            if b>0:y=iso[2*a+1,16:,16:]@y
        S[:,j]=normalize(y)
        assert all(np.array_equal(M@S[:,j],s*S[:,j]) for M,s in zip(W,w,strict=True))
    def act(M):
        # Known Spin(9) action on the active Fock minimal left module.
        H=np.zeros((256,256),dtype=np.complex128)
        q=M[:16,:16]
        assert np.array_equal(q,-q.T)
        for i,j in np.argwhere(np.triu(q,1)):
            d,r,s=action((int(i),int(j)))
            H[d,np.arange(256)]+=(r+1j*s)*q[i,j]/2
        return H
    roots=[]
    for j,a in enumerate(SIM):
        split=((2*j+1,2*j+4),(2*j+2,2*j+3)) if j<3 else ((7,0),(8,0))
        ops=[]
        for x,y in split:
            M=iso[x]@iso[y]
            comm=M@G[2:]-G[2:]@M
            Lv=np.einsum('aij,bji->ab',G[2:],comm)/32
            assert np.array_equal(np.einsum('ab,aij->bij',Lv,G[2:]),comm)
            R=dual(S)@M[16:,16:]@S
            U=dual(V)@Lv@V
            assert not R.imag.any() and not U.imag.any()
            ops.append((R,U,act(M)))
        roots.append(tuple(ops))
    return sw,tuple(vw),S,V,roots,cart


def wedge(M,k):
    keys=tuple(combinations(range(len(M)),k))
    y=np.zeros((len(keys),len(keys)),dtype=M.dtype)
    at={q:i for i,q in enumerate(keys)}
    for j,q in enumerate(keys):
        for a,x in enumerate(q):
            for r in np.flatnonzero(M[:,x]):
                z=q[:a]+(int(r),)+q[a+1:]
                if len(set(z))!=k:continue
                s=(-1)**sum(z[l]>z[h] for l,h in combinations(range(k),2))
                y[at[tuple(sorted(z))],j]+=s*M[r,x]
    return y


def H_carrier(files,sw,vw,S,V,roots):
    data={k:json.loads(f.read_text()) for k,f in files.items()}
    h,A,psi=physical_fields(files,data)
    den=lcm(*(a.denominator for B in (h,A,psi) for g in B for q in g.values() for a in q))
    val=lambda q:complex(int(q[0]*den),int(q[1]*den))
    vp=dual(V)
    sp=dual(S)
    a1=vp[2]
    i1=(2,4,6)
    Hv=np.zeros((3,256),dtype=np.complex128)
    for f,B in enumerate(h):
        Hv[0,f]=sum(val(z)*a1[x-2]*a1[y-2]*(1 if x==y else 2) for (x,y),z in B.items())
    for f,B in enumerate(A):
        for m,z in B.items():
            t=[a-2 for a in range(2,11) if m>>a&1]
            assert len(t)==3
            # Small exactly dyadic determinant with no integer round trip.
            from itertools import permutations
            c=sum((-1)**sum(v>u for v,u in combinations(q,2))*prod(vp[i1[j],t[q[j]]] for j in range(3))
                  for q in permutations(range(3)))
            Hv[1,f]+=val(z)*c
    for f,B in enumerate(psi):
        Hv[2,f]=sum(val(z)*a1[j//32-1]*sp[0,j%32-16] for j,z in B.items())
    weights=[(4,0,0,0),(2,2,2,0),(3,1,1,1)]
    vectors=[];allw=[]
    for v,w,expected in zip(Hv,weights,(44,84,128),strict=True):
        u=lcm(*(getattr(complex(t),a).as_integer_ratio()[1] for t in v for a in ('real','imag')))
        v=normalize(v*u)
        assert v.any()
        assert all(not (ops[0][2]@v).any() for ops in roots)
        basis=[(w,v)]
        groups=defaultdict(list);groups[w].append(v)
        i=0
        while i<len(basis):
            g,x=basis[i];i+=1
            for a,ops in zip(SIM,roots,strict=True):
                E=ops[1][2]
                y=apply(E,x,2)
                if not y.any():continue
                z=plus(g,neg(a))
                B=groups[z]
                z0=np.column_stack([*B,y])
                if len(rref(mod(z0).T,P)[1])>len(B):
                    B.append(y);basis.append((z,y))
                    assert len(basis)<=expected
        assert len(basis)==expected,(w,len(basis),expected)
        allw.extend(k for k,_ in basis);vectors.extend(v for _,v in basis)
    H=np.column_stack(vectors)
    assert len(rref(mod(H).T,P)[1])==256
    by=defaultdict(list)
    for i,w in enumerate(allw):by[w].append(i)
    hc=[]
    for a,ops in zip(SIM,roots,strict=True):
        cc=[]
        for ix,(_,_,E) in enumerate(ops):
            F=[]
            for j,w in enumerate(allw):
                z=plus(w,a if ix==0 else neg(a))
                v=E@H[:,j]
                if not v.any():F.append({});continue
                ids=by[z]
                u=coords([H[:,k] for k in ids],v)
                F.append({k:x for k,x in zip(ids,u,strict=True) if x})
            cc.append(F)
        hc.append(cc)
    news=[]
    for (_,E),r in zip(roots,hc,strict=True):news.append(r)
    return allw,H,news


def sparse(m):
    return [{int(r):Q(float(m[r,j].real)) for r in np.flatnonzero(m[:,j])}
            for j in range(len(m))]


def maskstep(m,S):
    while m:
        b=m&-m;a=b.bit_length()-1
        m^=b
        yield a


def exterior_step(m,S):
    for a in maskstep(m,S):
        for b,c in S[a].items():
            if not m>>b&1:
                lo,hi=sorted([a,b])
                z=(-1)**((m&(((1<<hi)-1)^((1<<(lo+1))-1))).bit_count())
                yield m^(1<<a)^(1<<b),c*z


def stage(root,out):
    files=paths(root);cl=json.loads(files['clifford'].read_text())
    sw,vw,S,V,roots,cart=spin_and_roots(cl)
    hw,H,hr=H_carrier(files,sw,vw,S,V,roots)
    sr=[[sparse(i[0]) for i in k] for k in roots]
    vr=[[sparse(i[1]) for i in k] for k in roots]
    out.mkdir(parents=True,exist_ok=True)
    z=out/'normal-bases.npz';np.savez_compressed(z,S=S,V=V,H=H,sw=sw,vw=vw,hw=hw)
    def serial(u):
        return [[[[int(j),int(v.numerator),int(v.denominator)] for j,v in s.items()] for s in f] for f in u]
    info=dict(schema='11d-selected-normal-Spin9-literal-Carriers-v1',
        physical_inputs={k:sh(f) for k,f in files.items()},simple_roots=SIM,
        radical=[serial(k) for k in sr],vector=[serial(k) for k in vr],active=[serial(k) for k in hr],
        bases_sha256=sh(z))
    (out/'literal-bases.json').write_text(json.dumps(info,sort_keys=True,separators=(',',':'))+'\n')
    print('all literal Spin9 carriers sealed',len(H),len(S),len(V),flush=True)


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('root','out'):a.add_argument(k,type=Path)
    stage(**vars(a.parse_args()))
