#!/usr/bin/env python3
"""Classify the quadratic transverse PBW-degree-31 flat target."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations
from math import gcd,lcm
from pathlib import Path

import numpy as np

from count_frozen_physical_anchor_packets import dimension
from run_frozen_flat_top_leading import load,put,sh
from sparse_exact_kernel import sparse_eliminate
from stage_frozen_Maxwell_B5_endpoint import POS,SIM,root_matrices
from stage_frozen_Maxwell_top_intertwiners import action_basis,gamma_matrices


def ordered(i):
    return (-1)**sum(a>b for j,a in enumerate(i) for b in i[j+1:]),tuple(sorted(i))


def strict_polynomial_residual(donor,gram,P):
    """Return the exact harmonic coefficient dictionary of slash(p) T(E I B).

    P consists of twice the Cartan gamma matrices. Thus the residual
    is multiplied by four, which does not affect the kernel.
    """
    q=[(j,k,int(gram[j,k])*(1+(j!=k))) for j,k in combinations(range(11),2)
       if gram[j,k]]
    assert q==[(j,j+1,4) for j in range(1,11,2)]
    assert gram[0,0]==1 and np.count_nonzero(gram)==11
    act=[[tuple((int(j),int(P[a,j,k])) for j in np.flatnonzero(P[a,:,k]))
          for k in range(32)] for a in range(11)]
    metric=[tuple((int(j),int(gram[j,k])) for j in np.flatnonzero(gram[:,k]))
            for k in range(11)]
    eo=defaultdict(int)
    for I,s,d in donor:
        for t,v in enumerate(I):
            J=I[:t]+I[t+1:]
            for a,g in metric[v]:
                for p in range(11):
                    if p in J:continue
                    sg,K=ordered((p,*J))
                    eo[K,s,tuple(sorted((a,p)))]+=d*g*sg*(-1)**t
    tr=defaultdict(int)
    for (I,s,w),d in eo.items():
        if not d: continue
        for t,v in enumerate(I):
            J=I[:t]+I[t+1:]
            for j,c in act[v][s]:tr[J,j,w]+=(-1)**t*d*c
    h=defaultdict(int)
    for (J,s,w),d in tr.items():
        if not d:continue
        for a in range(11):
            m=tuple(sorted((*w,a)))
            for j,c in act[a][s]:
                if m[:2]==(0,0):
                    for u,v,x in q:
                        h[J,j,tuple(sorted((u,v,m[2])))]+=-x*d*c
                else:h[J,j,m]+=d*c
    return {k:v for k,v in h.items() if v}


def run(fixture,out):
    cl=load(fixture)
    sw,vw,_,_,S,V,_=action_basis(cl)
    forms=list(combinations(range(11),3))
    eta=np.array([-1]+[1]*10)
    gram=V.T@np.diag(eta)@V
    assert not gram.imag.any()
    gram=gram.real.astype(np.int64)
    G=gamma_matrices(cl)*eta[:,None,None]
    U=np.einsum('ai,abc->ibc',V,G)
    SI=S.conj().T/np.sum(np.abs(S)**2,axis=0).round()[:,None]
    P=SI@U@S
    # Use a common integer scale for all slashes, including 1/2 entries.
    assert np.array_equal(2*P.real,(2*P.real).round()) and not P.imag.any()
    P=(2*P.real).astype(np.int64)
    assert all(not (P[j]@P[j]).any() for j in range(1,11))
    _,root=root_matrices(cl)
    operations=[root[POS.index(a)][0][:2] for a in SIM]
    configs=[]
    for k in range(4):
        high=(3,)*k+(1,)*(5-k)
        basis=[(I,j) for I in forms for j,w in enumerate(sw)
               if tuple(w[c]+sum(vw[t][c] for t in I) for c in range(5))==high]
        R=[]
        for E,B in operations:
            r=defaultdict(lambda:defaultdict(Q))
            for h,(I,j) in enumerate(basis):
                for d,x in E[j].items(): r[I,d][h]+=x
                for t,v in enumerate(I):
                    for w,x in B[v].items():
                        J=(*I[:t],w,*I[t+1:])
                        if len(set(J))!=3: continue
                        s,K=ordered(J); r[K,j][h]+=s*x
            R.extend(r.values())
        rank,fs,F=sparse_eliminate(R,len(basis))
        assert rank==len(basis)-1 and len(fs)==1
        c=fs[0]; x=[f.get(c,Q(0)) for f in F]
        den=lcm(*(v.denominator for v in x)); z=[int(v*den) for v in x]
        g=gcd(*z); z=[a//g for a in z]
        assert all(not sum(z[h]*b for h,b in row.items()) for row in R)
        witnesses=[]
        for p in range(1,11):
            ans=defaultdict(int)
            for (I,j),v in zip(basis,z,strict=True):
                if not v: continue
                for t,w in enumerate(I):
                    J=(*I[:t],*I[t+1:])
                    if p in J or not gram[p,w]: continue
                    s,K=ordered((p,*J))
                    for a in np.flatnonzero(P[p,:,j]):
                        ans[K,int(a)]+=s*(-1)**t*int(gram[p,w])*int(P[p,a,j])*v
            nonzero=sorted((I,j,v) for (I,j),v in ans.items() if v)
            if nonzero:
                I,j,v=nonzero[0]
                witnesses.append(dict(p_cartan_index=p,form=I,spin=j,numerator=v,
                                      nonzero_rows=len(nonzero)))
        assert bool(witnesses)==(k!=0),(k,witnesses)
        H=[(I,j,a) for (I,j),a in zip(basis,z,strict=True) if a]
        K=strict_polynomial_residual(H,gram,P)
        trace=defaultdict(int)
        for I,s,b in H:
            for t,v in enumerate(I):
                J=I[:t]+I[t+1:]
                for j in np.flatnonzero(P[v,:,s]):
                    trace[J,int(j)]+=(-1)**t*b*int(P[v,j,s])
        assert bool(K)==(k in (1,2))
        assert bool(any(trace.values()))==(k!=3)
        configs.append(dict(form_spin_level=k,doubled_highest_weight=high,
            irrep_dimension=dimension(high),highest_weight_slot_count=len(basis),
            highest_vector=H,strict_harmonic_residual_size=len(K),
            strict_harmonic_first_nonzero=next(iter(sorted(K.items())),None),
            gamma_trace_highest_vector_size=sum(bool(x) for x in trace.values()),
            nonzero_flatness_residual_null_controls=witnesses,
            analytic_zero=(k==0)))
    assert sum(z['irrep_dimension'] for z in configs)==165*32
    put(out,dict(fixture_sha256=sh(fixture),decomposition=configs,
        strict_quadratic_dimension=sum(x['irrep_dimension'] for x in configs
                                      if x['strict_harmonic_residual_size']==0),
        pure_radical_transverse_quadratic_dimension=32,
        analytic_zero_proof=('For the spinor copy, E I gamma_3 is E gamma(p) gamma_2; '
                             'for the gamma-traceless three-form-spinor, T I B=-I T B=0. '
                             'In each case the strict harmonic residual vanishes.')))


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('fixture','out'):a.add_argument(k,type=Path)
    run(**vars(a.parse_args()))
