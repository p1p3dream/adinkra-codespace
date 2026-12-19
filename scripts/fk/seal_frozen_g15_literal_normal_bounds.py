#!/usr/bin/env python3
"""Combine verified frozen grade-15 sectors with exact character ceilings."""

import argparse
import json
from pathlib import Path

from seal_frozen_literal_highest import inventory
from verify_descendant_prolongation_certificate import sha


def read(f):
    return json.loads(f.read_bytes())


def seal(root, extremal, reports, first_normal=None):
    a=root/'physical-dual-typed-first-local-gauge-20261119'
    paths=dict(extremal=extremal,
               character=a/'frozen-null-flat-source-all-grades-20261119'/'positive-normal-rank-floor.json',
               previous_row=a/'frozen-null-g19-literal-normal-tiles-20261119'/'sealed.json',
               generic_types=a/'frozen-null-flat-source-all-grades-20261119'/'precursor-normal-spin9-torsion-bounds.json',
               exact_quadratic_types=a/'frozen-null-flat-source-all-grades-20261119'/'precursor-quadratic-channels'/'final'/'sealed.json')
    ex,ch,prior=(read(paths[k]) for k in ('extremal','character','previous_row'))
    ranks=inventory(root,15,reports)
    assert ranks['independent_highest_weights']==156
    assert ranks['reachable_flat_matter_rank_upper_bound_regular_PBW']==0
    t=ch['graded_bounds_on_minimal_active_column']['15']
    assert t['forced_target_codimension']==ex['character_forced_deficit_minimal_active_column']==46332
    cap=t['precursor_target_dimension']
    assert cap==ranks['full_literal_target_dimension_minimal_active_column']
    hi=t['spin9_ceiling']
    lo=ranks['rank_lower_bound_minimal_active_column']
    assert hi==cap-46332 and 0<=lo<=hi
    known={'16,0,0,0':0}
    for f in reports:
        for b in read(f)['blocks']:
            w=','.join(map(str,b['doubled_highest_weight']))
            known[w]=max(b['joint_rank_lower_bound'],known.get(w,0))
    assert all(known[k]==n for k,n in ex['source_exact_ranks_by_doubled_weight'].items())
    reach=len(known)
    assert reach==1+ranks['tested_highest_weights']<=156
    unit=[256*lo,256*hi]
    assert prior['fourth_residue_zero_row_complete']
    previous={g:prior['weighted_prefixes'][f'beta_minus20_alpha_minus{g}'] for g in (20,24,28,32,36)}
    generic={tuple(x['doubled_highest_weight']):x for x in read(paths['generic_types'])['spin9_types']}
    assert (16,0,0,0) not in generic
    exact={tuple(x['doubled_highest_weight']):x for x in read(paths['exact_quadratic_types'])['types']}
    z=exact[(14,2,0,0)]
    assert z['multiplicities_exact']
    assert z['multiplicities_exponents_0_1_2_allowed']==[[5,0,0]]
    assert z['strict_projection_simple_factors']==0
    always_absent=sum(d for w,n,d in t['target_multiplicity_shortfall_by_weight'] if w in ([14,2,0,0],[16,0,0,0]))
    assert always_absent==33957+9867 and cap-always_absent==hi+2508
    normal=0
    if first_normal:
        paths['first_normal']=first_normal
        n=read(first_normal)
        assert n['weight']==[12,0,0,0] and (n['source_grade'],n['target_grade'])==(19,15)
        assert n['exact_tile_rank_multiplicity']==1
        normal=n['exact_tile_rank_regular_PBW']
        assert normal==2508*256
    return dict(schema='11d-frozen-grade15-literal-normal-bounds-v1',
                input_sha256={k:sha(f) for k,f in paths.items()}, literal_rank_evidence=ranks,
                actual_or_structurally_zero_sectors=reach, total_sectors=156,
                exact_radical_nilpotence_index=ex['exact_radical_nilpotence_index'],
                unit_rank_regular_PBW_interval=unit,
                exact_grade15_unit_rank=lo==hi,
                ordinary_literal_rank_defect_regular_PBW_interval=[256*(cap-hi),256*(cap-lo)],
                grade15_rows_unreachable_at_any_normal_order_regular_PBW=256*always_absent,
                weighted_prefix_intervals={'beta_minus16_alpha_minus16':unit,
                    **{f'beta_minus16_alpha_minus{k}':[v+unit[0]+normal,v+256*(cap-always_absent)] for k,v in previous.items()}},
                possible_positive_tile_destination_types=[[12,0,0,0]] if lo==hi else None,
                total_positive_tile_rank_cap_after_grade15_unit_closure_regular_PBW=2508*256,
                **(dict(exact_grade15_weighted_row=lo==hi,
                         grade19_to_grade15_verified_tile_rank_regular_PBW=normal) if first_normal else {}))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('extremal',type=Path)
    p.add_argument('reports',type=Path,nargs='+')
    p.add_argument('--first-normal',type=Path)
    args=p.parse_args()
    print(json.dumps(seal(**vars(args)),indent=2,sort_keys=True))
