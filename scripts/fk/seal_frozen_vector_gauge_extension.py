#!/usr/bin/env python3
"""Exact polynomial and Clifford controls for the ordinary vector extension."""

import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path

from check_frozen_flat_a3_injectivity import PIN,signed_comp,signed_transpose
from count_frozen_Maxwell_top_packet import SPIN,VECTOR,tensor
from count_frozen_physical_anchor_packets import donor
from run_frozen_flat_top_leading import load,put,sh

ETA=(-1,)+(1,)*10


def accumulate(a,key,u):
    z=a.get(key,0)+u
    if z:a[key]=z
    else:a.pop(key,None)


def normalized_metric(u,v,xi):
    a={}
    if v==xi:accumulate(a,u,1)
    if u==xi:accumulate(a,v,1)
    return a


def p_mul(a,p,factor,out):
    for q,c in a.items():accumulate(out,tuple(sorted((p,q))),c*factor)


def run(translation,clifford,base,output):
    assert sh(translation)==PIN
    a,b=load(translation),load(clifford)
    assert a['gamma_columns']==b['gamma_columns']
    metric_receipt=base/'dual-typed-first-local-kernel-receipt.json'
    missing=base/'frozen-strict-missing-gauge-module.json'
    assert metric_receipt.is_file() and missing.is_file()
    count=0
    for xi in range(11):
        for j in range(11):
            for u in range(11):
                z={}
                p_mul(normalized_metric(u,j,xi),u,1,z)
                p_mul(normalized_metric(u,u,xi),j,Fraction(-1,2),z)
                assert z==({(u,u):1} if j==xi else {})
                count+=1
            z={}
            for i in range(11):
                p_mul(normalized_metric(i,j,xi),i,ETA[i],z)
                p_mul(normalized_metric(i,i,xi),j,Fraction(-ETA[i],2),z)
            assert z==({(i,i):v for i,v in enumerate(ETA)} if j==xi else {})
    v,s=Counter(VECTOR),Counter(SPIN)
    h=tensor(v,s)-s
    left,right=donor(tensor(v,h),0),donor(tensor(v,s),0)
    copies=sum(left.get(w,0)*n for w,n in right.items())
    assert copies==2
    g=tuple(tuple(map(tuple,x)) for x in a['gamma_columns'])
    Cinv=tuple(map(tuple,b['C_inverse_columns']))
    C=tuple((j,-v) for j,v in Cinv)
    dg=[signed_comp(signed_comp(C,x),Cinv) for x in g]
    u,j,xi=1,2,3
    T1=signed_comp(signed_comp(g[u],C),signed_comp(dg[j],dg[xi]))
    T2=signed_comp(signed_comp(g[j],C),signed_comp(dg[u],dg[xi]))
    for v,w in zip(T1,T2,strict=True):assert v==(w[0],-w[1])
    assert signed_transpose(T1)==T2
    row=next((i,j) for i,j in combinations(range(32),2) if T1[j][0]==i)
    i,j=row
    c=T1[j][1]-T1[i][1]-T2[j][1]+T2[i][1]
    assert abs(c)==4
    # The leading frame projection contributes -1/11. Overall nonzero
    # metric phase and the normalization of the vector gauge are immaterial.
    put(output,dict(schema='11d-frozen-ordinary-vector-extension-exact-annihilator-v1',
        trace_reversed_metric_compositions_verified=121,
        square_multiplier_metric_coefficient_checks=count,
        independently_counted_one_D_frame_retraction_channels=copies,
        algebraic_scale_retraction_channels=1,
        nonzero_antisymmetric_D2_witness=dict(u_axis=1,output_axis=2,gauge_parameter_axis=3,
            D_slots=row,integer_coefficient_before_projection_scalar=c,
            projector_scalar='-1/11',nonzero_common_metric_phase_removed=True),
        exact_annihilator='full momentum origin ideal squared',
        q_pole_order_of_de_Donder_projection=1,
        independent_matter_gauge_lift_claim=False,
        input_sha256={p.name:sh(p) for p in (translation,clifford,metric_receipt,missing)}))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('translation','clifford','base','output'):
        p.add_argument(k,type=Path)
    run(**vars(p.parse_args()))
