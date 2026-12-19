#!/usr/bin/env python3
"""Necessary free-source capacity for full ordinary target extension."""
import argparse
import json
from pathlib import Path

from run_g27_cartan_stonkbot import publish
from seal_frozen_timelike_streamed_rank import orbit_size
from verify_descendant_prolongation_certificate import sha


def ceil_div(x,d):
    return (x+d-1)//d


def main():
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('rank_seal','gauge','component_chart','output'):
        a.add_argument(k,type=Path)
    z=a.parse_args()
    X,K,C=(json.loads(f.read_bytes()) for f in (z.rank_seal,z.gauge,z.component_chart))
    chart=[s for s in C['chart_checks'] if s['p']==[1]+[0]*10]
    assert len(chart)==1
    c=chart[0]
    assert c['ordinary_curvature_ranks']==[55,120,320] and c['ordinary_gauge_ranks']==[11,45,32]
    assert K['generic_component_rank_exact']==77 and K['generic_matter_ranks']==[45,32]
    d=2**16
    assert K['PBW_basis_multiplicity']==d*d
    if X.get('all_joint_ranks_exact'):
        read=lambda q:q['exact_joint_rank']
    else:
        read=lambda q:q['improved_rank_upper_bound']
    hi=[sum(orbit_size(w['doubled_weight'])*read(w)
            for w in X['weights'] if w['doubled_weight'][0]%2==i) for i in (0,1)]
    assert sum(hi)*d==X['joint_curvature_rank_interval_on_regular_PBW_module'][1]
    N=sum(c['ordinary_curvature_ranks'])
    G=sum(c['ordinary_gauge_ranks'])
    old_g=11
    assert (N,G)==(495,88) and G-old_g==77
    rows=[]
    for i,r in enumerate(hi):
        m=d//2
        miss=N*m-r
        miss_with_gauge=(N+G-old_g)*m-r
        assert miss_with_gauge==miss+77*m
        rows.append({'Cartan_output_parity':i,
                     'old_curvature_rank_upper_bound':r,
                     'missing_curvature_rank_lower_bound':miss,
                     'missing_full_potential_rank_lower_bound':miss_with_gauge,
                     'minimum_additional_free_field_components_for_all_curvatures':ceil_div(miss,m),
                     'minimum_additional_free_field_components_for_all_curvatures_and_gauges':ceil_div(miss_with_gauge,m)})
    out={'schema':'11d-frozen-timelike-necessary-free-extension-capacity-v1',
         'inputs':{f.name:sha(f) for f in (z.rank_seal,z.gauge,z.component_chart)},
         'simple_full_Clifford_module_dimension':d,
         'ordinary_target_curvatures_per_Fock_state':N,
         'ordinary_target_gauges_per_Fock_state':G,
         'old_target_gauge_image_per_Fock_state':old_g,
         'joint_rank_input_is_exact':bool(X.get('all_joint_ranks_exact')),
         'total_ungraded_lower_bound_for_all_curvatures_and_gauges':ceil_div(sum(q['missing_full_potential_rank_lower_bound'] for q in rows),d),
         'graded_minimum_additional_free_field_components_for_all_curvatures':max(q['minimum_additional_free_field_components_for_all_curvatures'] for q in rows),
         'graded_minimum_additional_free_field_components_for_all_curvatures_and_gauges':max(q['minimum_additional_free_field_components_for_all_curvatures_and_gauges'] for q in rows),
         'parity_blocks':rows,
         'scope':'Necessary generic count for an enlarged parity-graded free source retaining the old strict extraction. Assumes reachability of all independent ordinary off-shell curvature targets, and for the stronger count also all ordinary target gauge directions. No sufficiency, mass-shell claim, or bound for a replacement or constrained target.'}
    publish(z.output,out)
    print(hi,out['graded_minimum_additional_free_field_components_for_all_curvatures'],
          out['graded_minimum_additional_free_field_components_for_all_curvatures_and_gauges'],flush=True)


if __name__=='__main__':
    main()
