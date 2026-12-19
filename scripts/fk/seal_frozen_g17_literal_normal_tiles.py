#!/usr/bin/env python3
"""Bind the frozen grade-17 literal rank to the fourth residue-two normal row."""

import argparse
from hashlib import sha256
import json
from math import comb
from pathlib import Path

from seal_frozen_literal_highest import inventory


def read(path):
    return json.loads(path.read_bytes())


def seal(root, reports):
    a = root / 'physical-dual-typed-first-local-gauge-20261119'
    paths = {
        'previous_weighted_row': a / 'frozen-null-g21-literal-normal-tiles-20261119' / 'sealed.json',
        'whole_grade_unit_caps': a / 'frozen-null-flat-source-all-grades-20261119' / 'positive-normal-rank-floor.json',
        'strict_flat_target': a / 'frozen-flat-A3-null-complete-kernel.json',
    }
    j = {k: read(p) for k, p in paths.items()}
    rank = inventory(root, 17, reports)
    assert rank['independent_highest_weights'] == 150
    assert rank['reachable_flat_matter_rank_upper_bound_regular_PBW'] == 0
    assert j['strict_flat_target']['C_kernel_counts_per_active_coefficient']['9'] == 0
    cap = rank['full_literal_target_dimension_minimal_active_column']
    assert cap == (81*comb(16,9) + 102*comb(16,10) + 37*comb(16,11))*256
    target = j['whole_grade_unit_caps']['graded_bounds_on_minimal_active_column']['17']
    assert cap == target['spin9_ceiling'] == target['precursor_target_dimension']
    assert j['previous_weighted_row']['weighted_prefixes']['beta_minus22_alpha_minus22'] == 36711170048
    assert j['previous_weighted_row']['exponent_one_tile_25_to_21'] == 322961408
    old = j['previous_weighted_row']['weighted_prefixes']
    lo = rank['rank_lower_bound_minimal_active_column'] * 256
    hi = rank['rank_upper_bound_minimal_active_column'] * 256
    # Column grade 17 cannot reach a higher receiving grade. Its unit
    # rank adds independently. Adding the grade-17 target row can add at
    # most its full capacity regardless of the higher-column couplings.
    previous = {18: 0, **{n: old[f'beta_minus22_alpha_minus{n}'] for n in (22,26,30,34)}}
    row = {f'beta_minus18_alpha_minus{n}': [v+lo, v+hi] for n,v in previous.items()}
    out = {
        'schema': '11d-frozen-grade17-fourth-residue-two-normal-row-v1',
        'input_sha256': {k: sha256(p.read_bytes()).hexdigest() for k,p in paths.items()},
        'grade17_rank': rank,
        'unit_rank_regular_PBW_interval': [lo,hi],
        'weighted_prefix_intervals': row,
        'fourth_residue_two_row_complete': lo==hi,
    }
    if lo==hi:
        assert lo==cap*256 and rank['all_literal_rows_reached']
        out['weighted_prefixes'] = {k:v[0] for k,v in row.items()}
        out['positive_order_tiles_into_grade17'] = {f'{g}_to_17':0 for g in (21,25,29,33)}
        # The first precursor target index is -2. Right exterior
        # multiplication raises it by one; grade 17 has index 9.
        out['null_precursor_radical_nilpotence_bounds'] = [9,11]
    return out


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('reports',type=Path,nargs='+')
    a = p.parse_args()
    print(json.dumps(seal(a.root,a.reports),indent=2,sort_keys=True))
