#!/usr/bin/env python3
"""Classify the pure PBW30 strict flat target at quadratic momentum."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations
from math import gcd,lcm
from pathlib import Path

import numpy as np

from classify_frozen_flat_spinor31_quadratic import ordered,strict_polynomial_residual
from count_frozen_Maxwell_top_packet import SPIN,VECTOR,exterior,tensor
from count_frozen_physical_anchor_packets import dimension,donor
from run_frozen_flat_top_leading import load,put,sh
from sparse_exact_kernel import sparse_eliminate
from stage_frozen_Maxwell_B5_endpoint import POS,SIM,root_matrices
from stage_frozen_Maxwell_top_intertwiners import action_basis,gamma_matrices

PLANES=(3,1,0,2,4)


def old_order(w):
    return tuple(w[PLANES.index(j)] for j in range(5))


def add(out,key,value):
    v=out.get(key,0)+int(value)
    if v:out[key]=v
    else:out.pop(key,None)


def integer_basis(rows,n):
    rank,free,ans=sparse_eliminate(rows,n)
    result=[]
    for k in free:
        x=[y.get(k,Q(0)) for y in ans]
        d=lcm(*(v.denominator for v in x))
        z=[int(v*d) for v in x];h=gcd(*z);z=[v//h for v in z]
        assert all(sum(z[j]*y for j,y in row.items())==0 for row in rows)
        result.append(z)
    return rank,result


def trace(coeff,action):
    R={}
    for (I,s,t),v in coeff.items():
        for e,x in enumerate(I):
            J=I[:e]+I[e+1:]
            for a,c in action[x][s]:add(R,(J,a,t),(-1)**e*c*v)
    return R


def setup(fixture):
    cl=load(fixture)
    sw,vw,_,_,S,V,_=action_basis(cl)
    eta=np.array([-1]+[1]*10)
    gram=V.T@np.diag(eta)@V
    assert not gram.imag.any()
    gram=gram.real.astype(np.int64)
    G=gamma_matrices(cl)*eta[:,None,None]
    U=np.einsum('ai,abc->ibc',V,G)
    SI=S.conj().T/np.sum(np.abs(S)**2,axis=0).round()[:,None]
    P=2*(SI@U@S)
    assert np.array_equal(P.real,P.real.round()) and not P.imag.any()
    P=P.real.astype(np.int64)
    assert all(np.array_equal(P[a]@P[b]+P[b]@P[a],
                              8*gram[a,b]*np.eye(32,dtype=np.int64))
               for a in range(11) for b in range(11))
    A=[[tuple((int(j),int(P[a,j,k])) for j in np.flatnonzero(P[a,:,k]))
          for k in range(32)] for a in range(11)]
    W=2*np.linalg.inv(gram)
    assert np.array_equal(W,W.round())
    DP=np.einsum('ai,ajk->ijk',W.astype(np.int64),P)
    J=[{} for _ in range(32)]
    for a,b in combinations(range(11),2):
        z=DP[a]@DP[b]-DP[b]@DP[a]
        for r,s in np.argwhere(z):J[int(s)][(a,b),int(r)]=int(z[r,s])
    scale=None
    for s,j in enumerate(J):
        u=trace(trace({(I,k,0):v for (I,k),v in j.items()},A),A)
        assert list(u)==[((),s,0)]
        c=u[(),s,0];assert c
        if scale is None:scale=c
        assert scale==c
    _,root=root_matrices(cl)
    D=dict(zip(POS,root,strict=True)); ops=[]
    for h in SIM:
        a=old_order(h); rev=next(x for x in a if x)<0
        ep=D[tuple(-x for x in a)][1] if rev else D[a][0]
        ops.append(ep[:2])
    return sw,vw,gram,P,A,J,scale,ops


def hweight_rows(basis,ops):
    rows=[]
    for ES,EV in ops:
        r=defaultdict(lambda:defaultdict(Q))
        for z,(I,s,t) in enumerate(basis):
            for a,c in ES[s].items():
                if a==t:continue
                sg,J=ordered((a,t));r[I,*J][z]+=c*sg
            for a,c in ES[t].items():
                if a==s:continue
                sg,J=ordered((s,a));r[I,*J][z]+=c*sg
            for j,v in enumerate(I):
                for a,c in EV[v].items():
                    J=(*I[:j],a,*I[j+1:])
                    if len(set(J))!=3:continue
                    sg,W=ordered(J);r[W,s,t][z]+=c*sg
        rows.extend(r.values())
    return rows


def run(fixture,quadratic31,out):
    du=load(quadratic31)
    assert du['fixture_sha256']==sh(fixture)
    assert {v['irrep_dimension']:v['strict_harmonic_residual_size'] for v in du['decomposition']}=={
        32:0,320:350,1408:128,3520:0}
    assert [v['gamma_trace_highest_vector_size'] for v in du['decomposition']]==[20,5,1,0]
    sw,vw,G,P,A,J,c,ops=setup(fixture)
    multip=donor(tensor(exterior(VECTOR,3),exterior(SPIN,2)),0)
    cells={old_order(q):[] for q in multip}
    for I in combinations(range(11),3):
        w=tuple(sum(vw[j][k] for j in I) for k in range(5))
        for s,t in combinations(range(32),2):
            v=tuple(a+b+d for a,b,d in zip(w,sw[s],sw[t],strict=True))
            if v in cells:cells[v].append((I,s,t))
    S=[]
    for w,n in sorted(multip.items()):
        basis=cells[old_order(w)]
        r,H=integer_basis(hweight_rows(basis,ops),len(basis))
        assert r==len(basis)-n and len(H)==n
        residual=defaultdict(dict)
        for k,v in enumerate(H):
            z={}
            for (I,s,t),b in zip(basis,v,strict=True):
                if b:z[I,s,t]=b;z[I,t,s]=-b
            F=trace(z,A); a={key:c*b for key,b in F.items()}
            for (_,s,t),b in trace(trace(F,A),A).items():
                for (I,j),h in J[s].items():add(a,(I,j,t),-h*b)
            for q,b in a.items():residual[q][k]=Q(b)
        r,K=integer_basis(residual.values(),n)
        assert r+len(K)==n
        gens=[]
        for z in K:
            U=sum((v*np.asarray(h,dtype=object) for v,h in zip(z,H,strict=True)),
                  np.zeros(len(basis),dtype=object))
            C=[(I,s,t,int(v)) for (I,s,t),v in zip(basis,U,strict=True) if v]
            by=defaultdict(list)
            for I,s,t,h in C:by[t].append((I,s,h));by[s].append((I,t,-h))
            assert all(not strict_polynomial_residual(a,G,P) for a in by.values())
            gens.append(C)
        S.append(dict(highest_weight=w,highest_weight_old_axes=old_order(w),irrep_dimension=dimension(w),
                      donor_multiplicity=n,highest_weight_slot_count=len(basis),
                      projected_trace_rank=r,strict_multiplicity=len(K),
                      null_component_generators=gens))
        print(w,dimension(w),len(basis),n,'kernel',len(K),flush=True)
    assert sum(w['irrep_dimension']*w['donor_multiplicity'] for w in S)==81840
    put(out,dict(fixture_sha256=sh(fixture),quadratic31_receipt_sha256=sh(quadratic31),
        momentum_degree=2,PBW_degree=30,donor_dimension=81840,
        projected_trace_normalization=c,
        strict_quadratic_dimension=sum(w['irrep_dimension']*w['strict_multiplicity'] for w in S),
        decomposition=S,
        scope='Classification of the pure quadratic strict-flat target; not a frozen source lift.'))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('fixture','quadratic31','out'):p.add_argument(k,type=Path)
    run(**vars(p.parse_args()))
