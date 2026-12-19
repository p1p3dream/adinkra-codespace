#!/usr/bin/env python3
"""Characteristic-zero comparison of all three quadratic spinor couplings."""

import argparse
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, permutations
from pathlib import Path

from check_frozen_flat_a3_injectivity import PIN,accum,exterior_gamma
from check_frozen_flat_a3_null_socle import wedge
from classify_frozen_flat29_quadratic import roots
from classify_frozen_flat30_quadratic import integer_basis,old_order,setup
from count_frozen_Maxwell_top_packet import VECTOR,SPIN,exterior,tensor
from count_frozen_physical_anchor_packets import donor
from probe_frozen_flat_mixed_top_quadratic import ETA,FULL,FORMS,P,literal
from run_frozen_flat_top_leading import load,put,sh
from stage_frozen_Maxwell_top_intertwiners import action_basis

Z=(0,0)


def add(x,y):return x[0]+y[0],x[1]+y[1]
def neg(x):return -x[0],-x[1]
def mul(x,y):return x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]


def inv(x):
    d=x[0]**2+x[1]**2
    return Q(x[0])/d,-Q(x[1])/d


def push(dest,k,v):
    x=add(dest.get(k,Z),v)
    if x!=Z:dest[k]=x
    elif k in dest:del dest[k]


def exterior_columns(columns, axes):
    out={0:(1,0)}
    for a in axes:
        z={}
        for m,v in out.items():
            for b,u in columns[a]:
                bit=1<<b
                if m&bit:continue
                x=mul(v,u)
                push(z,m|bit,neg(x) if (m>>(b+1)).bit_count()&1 else x)
        out=z
    return out


def determinant(A):
    out=Z
    for p in permutations(range(len(A))):
        v=(1,0)
        for k,j in enumerate(p):v=mul(v,A[k][j])
        out=add(out,neg(v) if sum(a>b for k,a in enumerate(p) for b in p[k+1:])&1 else v)
    return out


def rank(column_maps):
    piv=[]; reduced=[]; seen=[]
    rows=sorted(set().union(*column_maps))
    for label in rows:
        row=[r.get(label,Z) for r in column_maps]
        for j,kept in zip(piv,reduced,strict=True):
            if row[j]!=Z:
                row=[add(x,neg(mul(row[j],y))) for x,y in zip(row,kept,strict=True)]
        j=next((j for j,v in enumerate(row) if v!=Z),None)
        if j is not None:
            piv.append(j); seen.append(label)
            reduced.append([mul(v,inv(row[j])) for v in row])
            if len(piv)==len(column_maps):break
    A=[[column_maps[j].get(k,Z) for j in piv] for k in seen]
    det=determinant(A)
    assert det!=Z
    return dict(rank=len(piv),row_labels=seen,column_ordinals=piv,minor=A,gaussian_determinant=det)


def complex_literal(A,g,bracket,contraction):
    a,b=[literal({k:v[j] for k,v in A.items() if v[j]},g,bracket,contraction) for j in (0,1)]
    return {k:(a.get(k,0),b.get(k,0)) for k in a.keys()|b.keys()}


def complex_wedge(A, contraction=False):
    a,b=[wedge(P,{k:v[j] for k,v in A.items() if v[j]},contract=contraction) for j in (0,1)]
    return {k:(a.get(k,0),b.get(k,0)) for k in a.keys()|b.keys()}


def run(translation,clifford,leading,output):
    assert sh(translation)==PIN
    X=load(translation); C=load(clifford); D=load(leading)
    assert D['fixture_sha256']==PIN and X['gamma_columns']==C['gamma_columns']
    assert {e['irrep_dimension']:e['excluded_by_leading_power'] for e in D['cases']}=={32:False,320:True,1408:True}
    g=[tuple(map(tuple,c)) for c in X['gamma_columns']]
    raw=X['translation_i_coefficients']
    bracket=tuple(tuple((b,c) for b in range(32) if (c:=raw[a][b][0]+raw[a][b][1])) for a in range(32))
    sw,vw,_,_,_,_,_,ops=setup(clifford)
    _,_,_,_,S,V,_=action_basis(C)
    lam=(1,1,1,1,1)
    target=old_order(lam)
    mult=donor(tensor(exterior(VECTOR,3),exterior(SPIN,3)),0)[lam]
    assert mult==3 and sw[31]==lam
    def wt(x,w):
        return tuple(sum(w[a][j] for a in x) for j in range(5))
    by=defaultdict(list)
    for t in combinations(range(32),3):by[wt(t,sw)].append(t)
    basis=[(f,t) for f in FORMS
           for t in by[tuple(a-b for a,b in zip(target,wt(f,vw),strict=True))]]
    rk,H=integer_basis(roots(basis,ops),len(basis))
    assert rk==len(basis)-3 and len(H)==3

    def columns(M, sign):
        assert (M.real==M.real.round()).all() and (M.imag==M.imag.round()).all()
        return [[(a,(sign[a]*int(M[a,j].real),sign[a]*int(M[a,j].imag)))
                 for a in range(len(sign)) if M[a,j]] for j in range(M.shape[1])]
    Vc,Sc=columns(V,ETA),columns(S,(1,)*32)
    form_cache={f:exterior_columns(Vc,f) for f in FORMS}
    spin_cache={t:exterior_columns(Sc,t) for _,t in basis}
    Y=[]
    donor_terms=[]
    for h in H:
        out={}
        active=0
        for coeff,(f,t) in zip(h,basis,strict=True):
            if not coeff:continue
            active+=1
            for fm,a in form_cache[f].items():
                for m,b in spin_cache[t].items():
                    orientation=(-1)**(sum(i for i in range(32) if m>>i&1)-3)
                    push(out,(fm,FULL^m),mul(mul(a,b),(coeff*orientation,0)))
        A2=complex_wedge(complex_wedge(out,True))
        assert not complex_wedge(A2) and not complex_wedge(A2,True)
        assert not complex_literal(A2,g,bracket,True)
        Y.append(complex_literal(A2,g,bracket,False))
        donor_terms.append(active)
    s0={s:v for s,v in Sc[31]}
    B={}
    for i in (0,1):
        w={((0),s):v[i] for s,v in s0.items() if v[i]}
        for (f,s),x in exterior_gamma(g,exterior_gamma(g,w,wedge=True),wedge=True).items():
            push(B,(f,FULL^(1<<s)),((-1)**s*x,0) if not i else (0,(-1)**s*x))
    A1=complex_wedge(B)
    assert not complex_literal(A1,g,bracket,False)
    Xc=complex_literal(A1,g,bracket,True)
    result=rank(Y+[Xc])
    put(output,dict(schema='11d-weight33-mixed-three-spinor-coupling-v1',
                    fixture_sha256=PIN,clifford_sha256=sh(clifford),leading_proof_sha256=sh(leading),
                    spinor_highest_cartesian_coordinates=s0,null_p=P,highest_basis_size=len(basis),
                    highest_root_rank=rk,covariant_quadratic_inputs=len(Y),spinor_weight=lam,
                    nonzero_highest_donor_terms=donor_terms,
                    nonzero_residual_rows=[len(x) for x in Y+[Xc]],
                    coefficient_column_rank=rank(Y),augmented_column_rank=result,
                    spinor_excluded_by_augmented_minor=result['rank']==4,
                    unresolved_if_no_augmented_gap=True))
    print(len(basis),rk,result['rank'],result['gaussian_determinant'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('translation','clifford','leading','output'):p.add_argument(k,type=Path)
    run(**vars(p.parse_args()))
