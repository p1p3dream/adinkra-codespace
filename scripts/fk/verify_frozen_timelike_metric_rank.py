#!/usr/bin/env python3
"""Replay the strict metric Gram identity and its missing Spin(10) summand."""
import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
import json
from math import comb, prod
from pathlib import Path

from check_frozen_flat_a3_injectivity import (
    PAIRS, PIN, SPATIAL, accum, axpy, metric_and_spin_checks, q_quad, signed_comp,
)
from run_g27_cartan_stonkbot import publish
from verify_component_curvature_chart import METRIC_INDEX,PAIRS as CURV_PAIRS,metric_readout,riemann
from verify_descendant_prolongation_certificate import sha

SYM=tuple(combinations_with_replacement(SPATIAL,2))
RHO=(8,6,4,2,0)


def plus(a,b):
    return tuple(x+y for x,y in zip(a,b,strict=True))


def dominant(w):
    q=sorted(range(5),key=lambda i:-abs(w[i]))
    x=[abs(w[i]) for i in q]
    if len(set(x))<5:
        return None,0
    if sum(t<0 for t in w)%2:
        x[-1]=-x[-1]
    sign=(-1)**sum(q[i]>q[j] for i,j in combinations(range(5),2))
    return tuple(x),sign


def irrep_dimension(w):
    x=plus(w,RHO)
    n=prod(x[i]**2-x[j]**2 for i,j in combinations(range(5),2))
    d=prod(RHO[i]**2-RHO[j]**2 for i,j in combinations(range(5),2))
    assert n>0 and n%d==0
    return n//d


def cast(w):
    return Fraction(sum(t*t+2*t*r for t,r in zip(w,RHO,strict=True)),4)


def fock_irreps(parity,exterior_parity=None):
    # A_rho times ch(Fock), using the Weyl denominator product.
    even,odd=Counter({(0,)*5:1}),Counter()
    for u in product((-1,1),repeat=5):
        if prod(u)==parity:
            even,odd=(even+Counter({plus(w,u):n for w,n in odd.items()}),
                      odd+Counter({plus(w,u):n for w,n in even.items()}))
    weights=even+odd if exterior_parity is None else (even,odd)[exterior_parity]
    assert weights.total()==2**(16-int(exterior_parity is not None))
    # Fold each exponent rho+w to the dominant chamber. Since the
    # Fock character is invariant, this is the Racah-Speiser readout.
    out=Counter()
    neg=tuple(-v for v in RHO)
    for w,k in weights.items():
        u,s=dominant(plus(RHO,w))
        if s:
            out[plus(u,neg)]+=s*k
    out={w:k for w,k in out.items() if k}
    assert all(k>0 for k in out.values())
    assert sum(k*irrep_dimension(w) for w,k in out.items())==weights.total()
    return out


def exact_spectrum():
    vectors=[tuple(2*s*int(i==j) for i in range(5)) for j in range(5) for s in (-1,1)]
    W=Counter(plus(a,b) for a,b in combinations_with_replacement(vectors,2))
    W[(0,)*5]-=1
    assert W.total()==54
    mu=(4,0,0,0,0)
    neg=tuple(-v for v in RHO)
    both=[]
    for ch in (-1,1):
        fock=fock_irreps(ch)
        levels=Counter()
        null=Counter()
        for w,k in fock.items():
            raised=plus(w,RHO)
            tens=Counter()
            for x,n in W.items():
                y,s=dominant(plus(raised,x))
                if s:
                    tens[plus(y,neg)]+=s*n
            assert all(n>=0 for n in tens.values())
            assert sum(n*irrep_dimension(v) for v,n in tens.items())==54*irrep_dimension(w)
            for v,n in tens.items():
                if not n:
                    continue
                value=64+4*(cast(w)+cast(mu)-cast(v))
                assert value.denominator==1 and value>=0
                levels[int(value)]+=k*n*irrep_dimension(v)
                if not value:
                    null[w,v]+=k*n
        assert null=={((8,0,0,0,0),(12,0,0,0,0)):1}
        assert levels[0]==4290 and levels.total()==54*2**16
        # Trace direction, independent of the traceless summands.
        levels[64]+=2**16
        both.append((fock,levels))
    assert both[0][1]==both[1][1]
    assert both[0][1].total()==55*2**16
    return both


def projector_polynomial(levels):
    nonzero=sorted(v for v in levels if v)
    pol=[Fraction(1)]
    for v in nonzero:
        b=pol+[Fraction(0)]
        for j,c in enumerate(pol):
            b[j+1]-=c/v
        pol=b
    sec=[-x for x in pol[1:]]
    def evaluate(f,v):
        s=0
        for c in reversed(f):
            s=v*s+c
        return s
    assert all(evaluate(pol,v)==int(v==0) for v in levels)
    assert all(v*evaluate(sec,v)==int(v!=0) for v in levels)
    encode=lambda xs:[[z.numerator,z.denominator] for z in xs]
    return {'nonzero_factors':nonzero,'missing_projector_coefficients_ascending':encode(pol),
            'image_section_multiplier_coefficients_ascending':encode(sec)}


def h(slot,a,b):
    return int(tuple(sorted((a,b)))==slot)


def sym_generator(i,j,src,a,b):
    return ((a==i)*h(src,j,b)-(a==j)*h(src,i,b)
           +(b==i)*h(src,a,j)-(b==j)*h(src,a,i))


def check_literal_metric(g,metric):
    labels=list(map(tuple,metric['h_component_labels']))
    assert labels==list(combinations_with_replacement(range(11),2))
    assert metric['Psi_coefficients']=='-2 eta'
    assert len(metric['typed_H_columns'])==320
    terms=0
    for i,rows in enumerate(metric['typed_H_columns']):
        b,s=divmod(i,32)
        b+=1
        z={}
        for d,k,(nr,dr,ni,di) in rows:
            a,c=labels[k]
            if not a:
                continue
            assert nr==0 and (16*ni)%di==0
            accum(z,(a,c,d),(16*ni)//di)
        want={}
        for a in SPATIAL:
            d,c=g[a][s]
            lo,hi=sorted((a,b))
            accum(want,(lo,hi,d),c*(2 if a==b else 1))
        assert z==want
        terms+=len(z)
    assert terms==3200
    return terms


def check_gram(g):
    Q={(i,j):q_quad(signed_comp(g[i],g[j])) for i,j in product(SPATIAL,repeat=2)}
    cells=0
    for src,(a,b) in product(SYM,repeat=2):
        literal={}
        for i in SPATIAL:
            axpy(literal,Q[a,i],h(src,i,b))
            axpy(literal,Q[b,i],h(src,i,a))
        wanted={0:64} if src==(a,b) else {}
        for i,j in PAIRS:
            c=sym_generator(i,j,src,a,b)
            if c:
                axpy(wanted,Q[i,j],c)
        assert literal==wanted,(src,a,b,literal,wanted)
        cells+=1
    assert cells==3025
    return cells


def check_weyl_rank_reduction():
    p=(1,)+(0,)*10
    unit=[tuple(int(j==a) for j in range(11)) for a in range(11)]
    ids={q:i for i,q in enumerate(CURV_PAIRS)}
    for src in SYM:
        R=riemann(p,{METRIC_INDEX[src]:1})
        Ric={}
        for a,n in enumerate(unit):
            axpy(Ric,metric_readout(R,n),-1 if a==0 else 1)
        trace=sum((-1 if i==0 else 1)*Ric.get(METRIC_INDEX[i,i],0) for i in range(11))
        for a,b in SYM:
            x,y=ids[0,a],ids[0,b]
            # 90 times the Weyl tensor, to avoid divisions.
            v=90*R.get((x,y),0)+10*Ric.get(METRIC_INDEX[a,b],0)
            if a==b:
                v-=10*Ric.get(METRIC_INDEX[0,0],0)+trace
            assert v==80*h(src,a,b)-8*(src[0]==src[1] and a==b)
    return len(SYM)**2


def fock_highest_weight():
    out=[]
    for chirality in (-1,1):
        w=[s for s in product((-1,1),repeat=5) if prod(s)==chirality]
        top=[s for s in w if s[0]>0]
        assert len(w)==16 and len(top)==8
        assert all(sum(s[j] for s in w)==0 for j in range(5))
        twice=tuple(sum(s[j] for s in top) for j in range(5))
        assert twice==(8,0,0,0,0)
        out.append({'chirality':chirality,'top_doubled_weight':twice,'weight_multiplicity':1})
    return out


def fock_vacuum_witness(g):
    # A=Gamma^1+i Gamma^2 acting on the Clifford generator column q.
    # Its rows are supported on 16 disjoint pairs. Choose the ordered
    # creation/annihilation chart for each pair so A q kills the vacuum.
    modes={}
    for s in range(32):
        u,x=g[1][s];v,y=g[2][s]
        assert u!=v
        pair=tuple(sorted((u,v)))
        tau=(x*y if u<v else -x*y)
        assert modes.setdefault(pair,tau)==tau
    assert len(modes)==16 and sorted(j for pair in modes for j in pair)==list(range(32))
    qvac={}
    for f,((u,v),tau) in enumerate(sorted(modes.items())):
        qvac[u]=(f,1)
        qvac[v]=(f,tau*1j)
    for s in range(32):
        u,x=g[1][s];v,y=g[2][s]
        f,z=qvac[u];ff,zz=qvac[v]
        assert f==ff and x*z+1j*y*zz==0
    # h=(e1+i e2)^2 times this nonzero vacuum is trace-free.
    assert 1+1j**2==0
    return [[*p,s] for p,s in sorted(modes.items())]


def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('results',type=Path)
    a.add_argument('output',type=Path)
    z=a.parse_args()
    root=z.results/'physical-fk-pure-primitive-source-20261119'
    r=z.results/'physical-fk-unchanged-descendant-prolongation-20261119'
    files={'literal_metric':root/'null-metric-clifford-fixture.json',
           'timelike_translation_and_gamma':r/'global-translation-20261119.json'}
    metric,cl=(json.loads(f.read_bytes()) for f in files.values())
    assert sha(files['timelike_translation_and_gamma'])==PIN
    g=[tuple(map(tuple,G)) for G in cl['gamma_columns']]
    metric_and_spin_checks(g,cl['translation_i_coefficients'])
    terms=check_literal_metric(g,metric)
    cells=check_gram(g)
    w_cells=check_weyl_rank_reduction()
    top=fock_highest_weight()
    modes=fock_vacuum_witness(g)
    d=2**16
    missing=comb(15,6)-comb(13,4)
    assert missing==4290
    spectrum=exact_spectrum()
    out={'schema':'11d-frozen-timelike-metric-Casimir-rank-v1',
         'inputs':{k:sha(v) for k,v in files.items()},
         'literal_spatial_metric_terms':terms,
         'gram_entries_compared_as_ordered_Clifford_polynomials':cells,
         'Weyl_spatial_tracefree_reconstruction_entries':w_cells,
         'gram_coefficients':{'identity':64,'L_dot_J':8},
         'top_Fock_highest_weights':top,'transverse_traceless_vacuum_annihilator_modes':modes,
         'Spin10_Fock_irrep_multiplicities_doubled_weights':
             [[(w,n) for w,n in sorted(fock.items())] for fock,_ in spectrum],
         'Gram_exact_eigenvalues_and_multiplicities':sorted(spectrum[0][1].items()),
         'polynomial_projector_and_right_inverse_on_image':projector_polynomial(spectrum[0][1]),
         'cokernel_highest_weight_orthonormal_coordinates':[6,0,0,0,0],
         'cokernel_dimension_on_simple_Clifford_module':missing,
         'exact_ordinary_metric_curvature_rank_on_simple_Clifford_module':55*d-missing,
         'exact_ordinary_metric_curvature_rank_on_regular_PBW_module':(55*d-missing)*d,
         'exact_ordinary_Weyl_curvature_rank_on_regular_PBW_module':(54*d-missing)*d,
         'exact_metric_potential_rank_with_vector_gradients_on_regular_PBW_module':(66*d-missing)*d,
         'generic_ordinary_combined_potential_invisible_lower_bound_on_regular_PBW_module':(90*d+missing)*d,
         'scope':'Unchanged typed Eq. (25) metric and independent scale. Exact generic nonnull metric curvature rank; not a claim for the combined metric and matter rank or the null fibre.'}
    publish(z.output,out)
    print(terms,cells,missing,55*d-missing,(55*d-missing)*d)


if __name__=='__main__':
    main()
