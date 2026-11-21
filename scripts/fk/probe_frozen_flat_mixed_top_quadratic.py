#!/usr/bin/env python3
"""Exact literal comparison for the first mixed momentum/PBW three-form channel."""

import argparse
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import numpy as np

from check_frozen_flat_a3_injectivity import PIN, accum, axpy, exterior_gamma, signed_comp
from check_frozen_flat_a3_null_socle import wedge
from count_frozen_Maxwell_top_packet import SPIN, VECTOR, exterior, tensor
from count_frozen_physical_anchor_packets import donor
from run_frozen_flat_top_leading import load, put, sh

N=32
FULL=(1<<N)-1
ETA=(-1,)+(1,)*10
FORMS=tuple(combinations(range(11),3))
PAIRS=tuple(combinations(range(11),2))
P=(1,1)+(0,)*9


def sign_order(axes):
    return (-1)**sum(a>b for j,a in enumerate(axes) for b in axes[j+1:])


def mask(axes):
    return sum(1<<a for a in axes)


def dual_clifford_three(g,charge):
    result={}
    for f in FORMS:
        a,b,c=f
        tensor=signed_comp(g[a],signed_comp(g[b],signed_comp(g[c],charge)))
        sgn=ETA[a]*ETA[b]*ETA[c]
        pairs={}
        for t,(s,z) in enumerate(tensor):
            assert s!=t and tensor[s]==(t,-z)
            if s<t:
                pairs[FULL^(1<<s)^(1<<t)]=sgn*z*(-1)**(s+t-1)
        assert len(pairs)==16
        result[f]=pairs
    return result


def bind_lorentz(g,charge):
    def matrix(columns):
        z=np.zeros((N,N),dtype=np.int64)
        for j,(i,v) in enumerate(columns):
            z[i,j]=v
        return z

    G=[matrix(c) for c in g]
    C=matrix(charge)
    assert np.array_equal(C,-C.T)
    for i,j in PAIRS:
        # R is twice the infinitesimal spin action.
        R=G[i]@G[j]
        assert not (R@C+C@R.T).any()
        for k in range(11):
            lhs=R@G[k]-G[k]@R
            rhs=2*((ETA[j]*G[i] if j==k else 0)-(ETA[i]*G[j] if i==k else 0))
            assert np.array_equal(lhs,rhs) if not np.isscalar(rhs) else not lhs.any()
    target=(2,2,0,0,0)
    copies=donor(tensor(exterior(VECTOR,3),exterior(SPIN,2)),0)[target]
    assert copies==1
    return copies


def candidate_donor(B, bank):
    i,j=B
    out={}
    for f, slots in bank.items():
        if (i in f)==(j in f):
            continue
        old=j if j in f else i
        new=i if old==j else j
        t=tuple(new if v==old else v for v in f)
        scale=(ETA[j] if old==j else -ETA[i])*sign_order(t)
        for word,v in slots.items():
            accum(out,(mask(t),word),scale*v)
    return out


def deriv(A, bracket, contraction):
    out=defaultdict(dict)
    for (form, word), v in A.items():
        todo=word if contraction else FULL^word
        while todo:
            bit=todo & -todo
            a=bit.bit_length()-1
            todo^=bit
            sign=(-1)**((word&(bit-1)).bit_count())
            if contraction:
                for b,w in bracket[a]:
                    accum(out[word^bit],(form,b),v*sign*w)
            else:
                accum(out[word^bit],(form,a),v*sign)
    return out


def potential(A,g,bracket,contraction):
    out={}
    for word,D in deriv(A,bracket,contraction).items():
        z=exterior_gamma(g,exterior_gamma(g,D))
        psi={k:15*v for k,v in z.items()}
        axpy(psi,exterior_gamma(g,exterior_gamma(g,z),wedge=True),-1)
        for (form,s),v in psi.items():
            out[word,form,s]=v
    return out


def literal(A,g,bracket,contraction):
    out=defaultdict(dict)
    for (word,form,s),v in potential(A,g,bracket,contraction).items():
        out[word][form,s]=v
    return {(word,form,s):x for word,D in out.items() for (form,s),x in wedge(P,D).items()}


def run(translation, clifford, output):
    assert sh(translation)==PIN
    a,b=load(translation),load(clifford)
    assert a['gamma_columns']==b['gamma_columns']
    g=tuple(tuple(map(tuple,x)) for x in a['gamma_columns'])
    charge=tuple((i,-j) for i,j in b['C_inverse_columns'])
    raw=a['translation_i_coefficients']
    for k in range(11):
        c=signed_comp(g[k],charge)
        assert all(raw[i][j][k]==(c[j][1] if c[j][0]==i else 0) for i in range(N) for j in range(N))
    hom=bind_lorentz(g,charge)
    bracket=tuple(tuple((b,c) for b in range(N) if (c:=raw[a][b][0]+raw[a][b][1]))
                  for a in range(N))
    bank=dual_clifford_three(g,charge)
    # Arithmetic is over integers. The actual contraction carries the common
    # Weyl factor i/2; the relative coefficient is reported before this factor.
    pairs=[]
    minor=None
    use=list(PAIRS)
    for B in use:
        donor=candidate_donor(B,bank)
        a1=wedge(P,{(mask(B),FULL):1})
        a2=wedge(P,wedge(P,donor,contract=True))
        assert not wedge(P,a1) and not wedge(P,a2) and not wedge(P,a2,contract=True)
        assert not literal(a1,g,bracket,False) and not literal(a2,g,bracket,True)
        x=literal(a1,g,bracket,True)
        y=literal(a2,g,bracket,False)
        row=next(iter(sorted(y)),None)
        observed=Fraction(-x.get(row,0),y[row]) if row is not None else None
        defect={k: x.get(k,0)+(observed or 0)*y.get(k,0) for k in x.keys()|y.keys()}
        nonzero=sorted(k for k,v in defect.items() if v)
        if nonzero and row is not None and minor is None:
            rr=nonzero[0]
            entries=[[x.get(row,0),y[row]],[x.get(rr,0),y.get(rr,0)]]
            det=entries[0][0]*entries[1][1]-entries[0][1]*entries[1][0]
            assert det
            minor=dict(donor_pair=B,literal_rows=[row,rr],entries=entries,determinant=det)
        pairs.append(dict(pair=B,first_rows=len(x),second_rows=len(y),fitted_coefficient=str(observed),
                          residual_rows=len(nonzero),
                          first_bad_row=None if not nonzero else [nonzero[0],str(defect[nonzero[0]])]))
    assert minor is not None
    put(output,dict(schema='11d-mixed-top-quadratic-literal-obstruction-v1',translation_sha256=sh(translation),
                    clifford_sha256=sh(clifford),null_p=list(P),compared_pairs=pairs,
                    Lorentz_commutators_verified=len(PAIRS)*11,weight34_tangential_hom_dimension=hom,
                    nonzero_augmented_minor=minor,leading_top_linear_summand_excluded=True,
                    full_literal_column_fixture=True,physical_off_shell_claim=False))
    print(minor,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('translation','clifford','output'):
        p.add_argument(k,type=Path)
    run(**vars(p.parse_args()))
