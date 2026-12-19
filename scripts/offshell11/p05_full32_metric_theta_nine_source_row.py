#!/usr/bin/env python3
"""A literal independent theta-nine source row over the sealed B8 top square."""
from pathlib import Path
from itertools import combinations
import json

import numpy as np
import p05_full32_metric_closed_source as S
from p05_full32_metric_b8_scalar_seal import determinant,digest

P=S.P
ZERO=(0,0)
ONE=(1,0)
II=(0,1)


def add(a,b):return (a[0]+b[0],a[1]+b[1])
def neg(a):return (-a[0],-a[1])
def mul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def sm(k,a):return (k*a[0],k*a[1])
def mod(a):return (a[0]+S.I*a[1])%P
def nz(a):return a!=ZERO
def one(k):return (int(k),0)
def word(m):return tuple(i for i in range(32) if (m>>i)&1)
def mask(w):return sum(1<<i for i in w)


def push(A,m,c):
    x=add(A.get(m,ZERO),c)
    if nz(x):A[m]=x
    elif m in A:del A[m]


def wedge(A,B):
    out={}
    for m,c in A.items():
        for n,d in B.items():
            if m&n:continue
            ph=(-1)**sum((n&((1<<j)-1)).bit_count() for j in word(m))
            push(out,m|n,sm(ph,mul(c,d)))
    return out


def lin(a):
    return {1<<j:v for j,v in enumerate(a) if nz(v)}


def interior(A,X):
    out={}
    for m,c in X.items():
        for j,x in A.items():
            bit=1<<j
            if m&bit:
                ph=(-1)**((m&(bit-1)).bit_count())
                push(out,m^bit,sm(ph,mul(x,c)))
    return out


def main():
    d=S.D.R.DIR
    p=d/"p05_full32_metric_b8_curvature_pilot-20261203.json"
    b=json.loads(p.read_bytes())
    assert b["genuine_only_full_chart_surjectivity"]
    M=np.array(b["genuine_chart_square_in_natural_row_order"],dtype=np.int64)
    assert M.shape==(42,42) and b["natural_row_order_minor"]==8949
    S.bind()
    g=S.Source()
    G,C=g.G,g.C
    assert np.array_equal(C.T,-C)
    a={16:ONE,18:II}
    v=20
    rad=(0,1,2,4,5,6);act=(17,20,21)
    lab=rad+act
    radmask=mask(rad)
    def slash(I):
        m=np.eye(32,dtype=np.int64)
        for j in I:m=m@G[j]
        return m
    def cvrow(M):
        return [(int(M[16,j]),int(M[18,j])) for j in range(32)]
    def left_right(M):
        return (int(M[16,16])-int(M[18,18]),int(M[16,18])+int(M[18,16]))
    assert all(left_right(C@gm)==ZERO for gm in G)
    A=lin(cvrow(C))
    theta=lin([one(t) for t in C[v]])
    assert theta=={1<<5:ONE}
    # 2 slash(k) is G0-G1. The C10 definition below uses 2k;
    # d_k carries the pinned half slash and its minus sign.
    wedge2k=lin(cvrow(C@(G[0]-G[1])))
    assert wedge2k=={1<<16:(2,0),1<<18:(0,2)}
    assert not set(act)&{16,18}
    K={mask((i,j)):one(C[i,j]) for i,j in combinations(range(32),2) if C[i,j]}
    K2=wedge(K,K);K3=wedge(K2,K);K4=wedge(K3,K)
    assert interior(a,K)==A
    F={}
    for I in combinations(range(11),4):
        s=np.zeros((32,32),dtype=np.int64)
        for i,w in ((0,1),(1,-1)):
            if i not in I:s+=w*slash((i,*I))
        # Raise the four contracted indices exactly in the fixed metric.
        c=sm(-1 if 0 in I else 1,left_right(C@s))
        if nz(c):F[I]=c
    assert len(F)==14 and all(min(I)>=2 for I in F)
    G2={I:C@slash(I) for I in combinations(range(11),2)}
    p2={}
    for I,f in F.items():
        for h in combinations(range(4),2):
            j=tuple(i for i in range(4) if i not in h)
            s=(-1)**sum(a>b for a in h for b in j)
            U=G2[tuple(I[i] for i in h)]
            V=G2[tuple(I[i] for i in j)]
            u=lin([one(z) for z in U[v]])
            w=lin(cvrow(V))
            assert not interior(a,u) and not interior(a,w)
            for m,c in wedge(u,w).items():push(p2,m,sm(s,mul(f,c)))
    pre=wedge(K4,p2)
    direct=interior(a,pre)
    formula={m:sm(4,c) for m,c in wedge(wedge(K3,A),p2).items()}
    assert direct==formula
    unit=direct[mask(lab)]
    assert unit==(-576,0)
    # Independent literal dot over all summands contributing to this row.
    contributions=[]
    for i in word(mask(lab)):
        t=mask(lab)^(1<<i)
        if (1<<i) in A:
            for k,c in K3.items():
                if k&t!=k:continue
                y=t^k
                if y not in p2:continue
                ph=(-1)**(sum(((((1<<i)|y)&((1<<j)-1)).bit_count()) for j in word(k))
                            +(y&((1<<i)-1)).bit_count())
                z=sm(4*ph,mul(mul(c,A[1<<i]),p2[y]))
                contributions.append(dict(k_three=word(k),q0_K_index=i,two_theta=word(y),coefficient=z))
    raw=ZERO
    for z in contributions:raw=add(raw,z["coefficient"])
    assert raw==unit
    # Moving the prescribed -Theta through the four lower ordered labels.
    yword=tuple(i for i in lab if i!=5)
    src=wedge(theta,{mask(yword):ONE})
    assert src=={mask(lab):ONE}
    def apply_ordered(word0,X):
        for i in reversed(word0):X=interior({i:ONE},X)
        return X
    measured_y=apply_ordered(rad,{mask(lab):ONE})
    measured_y8=apply_ordered(tuple(i for i in rad if i!=5),{mask(yword):ONE})
    assert measured_y=={mask(act):(-1,0)} and measured_y8=={mask(act):ONE}
    suffix_sign=(-1)**sum(i>5 for i in rad)
    assert suffix_sign==-1
    # Old 42 rows are zero on dC10 by degree. The new row annihilates the
    # companions of all old B8 columns by literal momentum support, not
    # by re-evaluating any old column. Audit the expanded square only.
    join=np.zeros((43,43),dtype=np.int64)
    join[:42,:42]=M
    join[42,42]=mod(unit)
    det=determinant(join,P)
    assert det==8949*mod(unit)%P!=0
    print(json.dumps(dict(
        schema="p05-metric-theta-nine-independent-source-row-v1",
        prior_square_sha256=digest(p),prior_square_unit=8949,prime=P,gaussian_i=S.I,
        polarization="spectator v=e20 in Theta(v)=v^T C theta; a=e16+i e18",
        six_radical_word=rad,three_active_word=act,full_word=lab,
        prescribed="negative coefficient of Phi_1(k;y) at a and in y8_theta_word, y=E_met(k) ell^2",
        y8_theta_word=yword,Theta_factor_index=5,Theta_insertion_sign=1,prescription_sign=-1,
        source_coefficient_numeric=None,
        six_word_literal_derivative_sign=-1,five_word_literal_derivative_sign=1,
        graded_commutator_suffix_sign=suffix_sign,
        momentum_wedge_support=sorted(word(k)[0] for k in wedge2k),
        no_old_B8_theta_nine_contribution=True,old_forty_two_rows_zero_on_dC10=True,
        vector_primitive="K^4 sum_I (lambda^T C Gamma_(2k wedge I) lambda) * raised four-index pairing with the alternated (v^T C Gamma_ij theta)(lambda^T C Gamma_lm theta)",
        transverse_rank_five_sources=[(k,c) for k,c in F.items()],
        comparison_coefficients_checked=len(direct),right_read_exact_gaussian=unit,
        contributing_terms=contributions,coupled_43_row_unit=det,
        scope="Exact one-row extension, no full theta-nine fit. Source scalar left symbolic in the literal Phi_1 circuit. No A6=0 restriction used for necessity."
    ),indent=2))


if __name__=="__main__":main()
