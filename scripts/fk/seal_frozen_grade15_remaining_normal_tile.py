#!/usr/bin/env python3
"""Narrow the grade-15 positive normal tile after the unit rank reaches its cap."""

import argparse
from collections import Counter
import json
from pathlib import Path

from check_frozen_g27_cartan_rank_dimensions import actual_fock
from seal_frozen_precursor_normal_spin9 import grade_chars
from verify_descendant_prolongation_certificate import sha


def read(f):
    return json.loads(f.read_bytes())


def verify(root,bounds):
    a=root/'physical-dual-typed-first-local-gauge-20261119'
    paths=dict(bounds=bounds,
        clifford=root/'physical-fk-pure-primitive-source-20261119'/'null-clifford-section-complete-fixture.json',
        grade23=a/'frozen-null-flat-source-all-grades-20261119'/'grade23-sealed.json',
        grade19=a/'frozen-null-g19-literal-normal-tiles-20261119'/'grade19-sealed.json',
        strict_flat=a/'frozen-flat-A3-null-complete-kernel.json')
    info=read(bounds)
    assert info['total_positive_tile_rank_cap_after_grade15_unit_closure_regular_PBW']==642048
    for k in ('grade19','grade23'):
        assert read(paths[k])['all_literal_rows_reached']
    F=Counter(actual_fock(read(paths['clifford'])).values())
    assert max(w[0] for w in F)==4
    flat=read(paths['strict_flat'])['C_kernel_counts_per_active_coefficient']
    assert min(int(g) for g,n in flat.items() if n)==12
    # The strict C part is in Λ²V times Λ^rS, r>=12.
    # In a doubled component its character is bounded by 2+(16-r)+4.
    # The separately recorded b socle is V in exterior degree 16.
    # Thus the strict projection has no kernel in the weight below.
    w=(12,0,0,0)
    grades=grade_chars(F)
    x={g:[grades[-g-1][i][w] for i in (1,2)] for g in (15,19,23,27,31,35)}
    assert x=={15:[11,12],19:[6,4],23:[1,1],27:[0,0],31:[0,0],35:[0,0]}
    assert x[23][0]==x[23][1]==1
    return dict(schema='11d-frozen-grade15-remaining-first-normal-tile-v1',
                input_sha256={k:sha(p) for k,p in paths.items()},
                condition='Grade-15 characteristic-zero unit rank attains its independently counted character ceiling.',
                condition_already_verified=info['exact_grade15_unit_rank'],
                doubled_highest_weight=list(w),
                remaining_weighted_source_and_target_multiplicities=x,
                grade23_unit_consumes_entire_source_type=True,
                only_possible_positive_tile_after_unit_closure={'source_grade':19,'target_grade':15,'normal_exponent':1,
                    'rank_interval_regular_PBW':[0,642048]},
                higher_tiles_into_grade15_after_unit_closure_zero=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('bounds',type=Path)
    print(json.dumps(verify(**vars(p.parse_args())),indent=2,sort_keys=True))
