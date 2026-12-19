#!/usr/bin/env python3
"""Recompute the exact carrier and pole data for the saturated kernel theorem."""

import argparse
from collections import Counter
from math import comb
from pathlib import Path
from itertools import combinations

from check_frozen_flat_a3_injectivity import PIN,S,signed_comp,signed_transpose
from count_frozen_Maxwell_top_packet import SPIN,VECTOR,tensor
from count_frozen_physical_anchor_packets import donor
from run_frozen_flat_top_leading import load,put,sh


def run(base,out):
    W=base/'frozen-source-weighted-normal-rank-profile.json'
    T=base/'frozen-timelike-complete-ordinary-image-quotient-characters.json'
    F=base/'frozen-timelike-literal-Cartan-v2-full-exact-rank.json'
    M=base/'frozen-strict-missing-gauge-module.json'
    X=base.parent/'physical-fk-unchanged-descendant-prolongation-20261119/global-translation-20261119.json'
    w,t,f,m=map(load,(W,T,F,M))
    assert sh(X)==PIN
    x=load(X)
    B=x['translation_i_coefficients']
    assert all(B[i][j][0]==int(i==j) for i in range(S) for j in range(S))
    g=tuple(tuple(map(tuple,v)) for v in x['gamma_columns'])
    for i,j in combinations(range(1,11),2):
        A=signed_comp(g[i],g[j])
        assert signed_transpose(A)==tuple((a,-v) for a,v in A)
    # Two spin weights each of multiplicity sixteen. The vector has
    # two distinct nonzero weights and nine invariant directions.
    spin={-1:16,1:16}
    vector={-2:1,0:9,2:1}
    full=Counter()
    for a,x in spin.items():
        for b,y in vector.items():
            full[a+b]+=x*y
    # The gamma trace removes one complete spinor. Then the relative
    # frame rescaling subtracts one from the frame exponent.
    frame={i-1:v-spin.get(i,0) for i,v in full.items()}
    assert sum(frame.values())==320
    frame[0]+=1
    assert frame=={-4:16,-2:144,0:145,2:16}
    weights=Counter()
    for i,v in frame.items():
        for j in range(17):
            weights[i-2*j]+=v*comb(16,j)*2**16
    assert {int(a):b for a,b in w['scalar_and_frame_source_counts_by_tau_weight'].items()}==weights
    e=max((b-a)//4 for a in weights for b in weights if b>=a and (b-a)%4==0)
    assert min(weights)==-36 and max(weights)==2 and e==9
    free_column_degrees={
        (4*e+eps_in-eps_out-g)//2
        for eps_in in (0,1) for eps_out in (0,1) for g in range(33)
        if (4*e+eps_in-eps_out-g)%2==0}
    assert min(free_column_degrees)==2 and max(free_column_degrees)==18
    zero_pole_slots=sorted((ei,eo,g,d) for ei in (0,1) for eo in (0,1)
                          for g in range(33) for d in range(18) if 2*d+g+eo==ei)
    assert zero_pole_slots==[(0,0,0,0),(1,0,1,0),(1,1,0,0)]
    s=Counter(SPIN)
    gamma_traceless=tensor(Counter(VECTOR),s)-s
    assert sum(gamma_traceless.values())==320
    assert donor(gamma_traceless,0)=={(3,1,1,1,1):1}
    assert donor(s,0)=={(1,1,1,1,1):1}
    D=t['one_minimal_Clifford_module_dimension']
    assert D==2**16 and sum(weights.values())==321*D*D
    R=t['exact_joint_ordinary_curvature_rank_on_minimal_module']
    assert f['all_joint_ranks_exact'] and f['joint_curvature_rank_interval_on_regular_PBW_module']==[D*R,D*R]
    assert t['inputs'][F.name]==sh(F) and t['inputs'][M.name]==sh(M)
    r=R+11*D
    k=321*D-r
    assert k==t['ordinary_source_curvature_invisible_mod_ordinary_vector_gauge_dimension_on_minimal_module']
    assert k*D==t['ordinary_source_curvature_invisible_mod_ordinary_vector_gauge_dimension_on_regular_PBW_module']
    assert (r,k)==(14823455,6213601)
    put(out,dict(schema='11d-frozen-ordinary-q-saturated-kernel-presentation-v1',
        reference_precursor_rank_per_minimal_Clifford_module=r,
        reference_invisible_rank_per_minimal_Clifford_module=k,
        reference_minimal_Clifford_module_dimension=D,
        exact_generic_ordinary_kernel_rank_on_regular_PBW_module=(k+11*D)*D,
        exact_invisible_kernel_rank_on_regular_PBW_module=k*D,
        forward_source_tau_weight_interval=[min(weights),max(weights)],
        source_tau_external_weights=frame,source_tau_weights=weights,
        permitted_pole_order_in_q_at_most=e,
        equivariant_direct_projector_pole_order_in_q_at_least=1,
        maximum_central_momentum_degree_in_free_operator_columns=max(free_column_degrees),
        maximum_D_or_p_weight_of_operator_columns=4*e+1,
        zero_pole_slots_in_order_input_frame_output_frame_PBW_momentum=zero_pole_slots,
        no_polynomial_right_PBW_direct_summand_invisible_or_curvature_kernel=True,
        polynomial_ID='G=q^9 P; G^2=q^9 G; ker(F_pot)=im(G):q^9',
        exact_parameter_equation='G y=q^9 x',
        arithmetic_checked_for_literal_weight_and_rank_data=True,
        compact_timelike_spin_adjoint_checks=45,
        projector_is_exact_implicit_formula_not_expanded_payload=True,
        free_source_gauge_parameter_presentation_claim=False,
        independent_ordinary_matter_gauge_lift_claim=False,
        input_sha256={p.name:sh(p) for p in (W,T,F,M,X)}))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('base',type=Path);p.add_argument('out',type=Path)
    run(**vars(p.parse_args()))
