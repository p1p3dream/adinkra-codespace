#!/usr/bin/env python3
"""Full residual overlap after exact H averaging at the single-plane nodes."""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
import json
import numpy as np

import p05_full32_nonminimal_metric_adjoint_action as R
import p05_full32_nonminimal_metric_frame_contraction as F
import p05_full32_nonminimal_metric_five_radical_euler as A

P,I,WORD=F.P,F.I,F.WORD
DIR=A.ROOT/'docs/11d-offshell-work/P05'
DIGEST={
 'p05_full32_nonminimal_metric_extreme_radial-20261203.json':
  '921548e7d565adeda4b64a1644d00dcde599c7b72e60e6d5fadc24baa595e6df',
 'p05_full32_nonminimal_metric_frame_contraction-20261203.json':
  '9e3c49b94747d8c6c1362dc553e5705b0b022c0216ee62f637d724eff2ffce04',
}


def red(x):
    x=Q(x)
    return x.numerator*pow(x.denominator,-1,P)%P


def initial():
    x=Counter()
    for n18 in range(4):
        lam=(16,)*(3-n18)+(18,)*n18
        c=pow(I,n18,P)*pow(F.fact(lam),-1,P)
        for j,k in ((16,1),(18,I)):
            col,s=R.monomial(lam+(j,)+WORD+(16,),c*k)
            F.push(x,col,s)
    assert len(x)==8
    return x


def averaged_bras(G):
    mat=[G[0]@G[j] for j in range(2,11)]
    moves=[]
    for m in mat:
        assert (np.count_nonzero(m,axis=1)==1).all()
        assert not m[:16,:16].any() and not m[16:,16:].any()
        ix=np.argmax(abs(m),axis=1)
        moves.append([(int(k),int(m[j,k])) for j,k in enumerate(ix)])
    # The dual lift uses c I +/- i s G0 G_n, with the sign immaterial
    # because exactly 2 or 4 slots are chosen. Pairing occurs before q0.
    out=[Counter(),Counter()]
    for k,c in initial().items():
        lo=[j for j in range(3,11) if k[j]<16]
        hi=[j for j in range(3,11) if k[j]>=16]
        assert (len(lo),len(hi))==(6,2)
        def add(which, positions, axes, coeff):
            a=list(k)
            for j,l in zip(positions,axes):
                a[j],z=moves[l][a[j]]
                coeff*=z
            m,b=R.monomial(a,coeff)
            if m is not None:
                F.push(out[which],m,b)
        c2=-c*pow(9,-1,P)
        c4=c*pow(9*11,-1,P)
        for i,j in product(lo,hi):
            for l in range(9):
                add(0,(i,j),(l,l),c2)
        for i,j in combinations(lo,2):
            positions=(i,j,*hi)
            for l,m in product(range(9),repeat=2):
                for axes in ((l,l,m,m),(l,m,l,m),(l,m,m,l)):
                    add(1,positions,axes,c4)
    return out


def main():
    rec={}
    for f,h in DIGEST.items():
        raw=(DIR/f).read_bytes()
        assert sha256(raw).hexdigest()==h
        rec[f]=json.loads(raw)
    extreme,mom=rec.values()
    for k,h in A.BINDS.items():
        if 'susy_euler_polynomial' not in k:
            assert sha256((A.R/k).read_bytes()).hexdigest()==h
    folder='h_spinor_1760_physical_join_v1'
    fname='device_report.json.basis.bin'
    G=A.load(folder,16392,(11,32,32),'i1',b'H1760MJ1',fname).astype(np.int64)
    C=A.load(folder,16392+11264,(32,32),'i1',b'H1760MJ1',fname).astype(np.int64)
    seq=averaged_bras(G)
    tests,stats=zip(*(F.residual_read(C,b) for b in seq))
    ev=F.evaluator()
    raw=[ev(t)[0][1] for t in tests]
    denom=mom['finite_comparison_common_denominator']
    scale=-pow(16*denom,-1,P)
    base,cas=mom['whole_residual_contractions_finite_comparison_normalized']
    two,four=[x*scale%P for x in raw]
    # Full H invariance identifies all 18 mixed plane second derivatives.
    assert (54*base-9*two)%P==cas
    kval=[]
    remaining=[]
    for index,n,w in zip(extreme['node_indices_zero_based'],
                         extreme['remaining_nodes_half_angle_tangents'],
                         extreme['remaining_extreme_weights']):
        t,h=map(Q,n)
        if h:
            remaining.append(index)
            continue
        assert t
        f=(base+red(t*t)*two+red(t**4)*four)*red((1+t*t)**-6)%P
        kval.append([index,n,w,f])
    assert kval[0][1]==['1','0']
    before=extreme['known_partial_sum_finite_comparison_residue']
    after=(before+sum(red(w)*f for _,_,w,f in kval))%P
    print(json.dumps({
       'schema':'p05-full32-nonminimal-metric-single-plane-v1',
       'bound_receipt_sha256':DIGEST,'prime':P,
       'averaged_bra_support_by_swap_count':[len(b) for b in seq],
       'raw_top_harmonic_request_counts':stats,
       'raw_two_and_four_swap_contractions':raw,
       'physical_polynomial_coefficients_zero_two_four':[base,two,four],
       'first_nonidentity_node_full_residual_overlap':kval[0][-1],
       'computed_single_plane_nodes_index_tangents_weight_overlap':kval,
       'known_partial_projector_sum_after_single_plane':after,
       'remaining_two_plane_node_indices':remaining,
       'scope':'Full residual single-plane averages and partial projector sum only; nontrivial two-plane overlaps remain.',
    },indent=2))


if __name__=='__main__':
    main()
