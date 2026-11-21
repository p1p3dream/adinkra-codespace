#!/usr/bin/env python3
"""Check whether the frozen source reaches the entire strict null-flat matter kernel."""

import argparse
import json
from pathlib import Path

from verify_descendant_prolongation_certificate import sha


def verify(results, grade23, require_full=False):
    d = results/'physical-dual-typed-first-local-gauge-20261119'
    paths = dict(g23=grade23,
                 g25=d/'frozen-null-g25-literal-source-20261119'/'sealed.json',
                 g27=d/'frozen-null-g27-literal-normal-tiles-20261119'/'sealed.json',
                 g29=d/'frozen-null-g29-literal-normal-tiles-20261119'/'sealed.json',
                 first=d/'frozen-source-first-weighted-normal-tiles.json',
                 target=d/'frozen-flat-A3-null-complete-kernel.json',
                 strict=d/'frozen-strict-normal-elementary-divisors.json')
    g23,g25,g27,g29,first,target,strict = [json.loads(p.read_text()) for p in paths.values()]
    k = target['C_kernel_counts_per_active_coefficient']
    assert all(k[str(j)] == 0 for j in range(12))
    b = target['b_socle_parameters_per_active_coefficient']
    active = target['active_regular_algebra_dimension']
    assert active == 65536
    assert strict['normal_exponent_two_or_higher_multiplicity'] == 0
    expected = {g: active*(k[str((g+1)//2)]+(b if g==29 else 0))
                for g in (23,25,27,29,31)}
    cap = target['total_flat_matter_potential_dimension']
    assert cap == sum(expected.values()) == strict['normal_exponent_one_multiplicity'] == 757202944
    assert g25['grade'] == 25 and g27['all_literal_rows_reached'] and g25['all_literal_rows_reached']
    assert g25['reachable_flat_matter_rank_lower_bound_regular_PBW'] == expected[25]
    assert g27['flat_matter_reachable_at_fixed_metric_lower_bound_on_regular_PBW'] == expected[27]
    assert g29['literal_grade29_precursor_rank_on_regular_PBW'] == 1398*active
    assert g29['literal_grade29_precursor_rank_on_regular_PBW'] - first['unit_grade29_rank_on_regular_PBW'] == expected[29]
    assert first['precursor_grade31_exact_rank']-first['settled_previous_rank_prefix_beta_minus32_alpha_minus32'] == expected[31]
    assert g23['grade'] == 23 and g23['reachable_flat_matter_rank_upper_bound_regular_PBW'] == expected[23]
    lo23 = g23['reachable_flat_matter_rank_lower_bound_regular_PBW']
    assert 0 <= lo23 <= expected[23]
    complete = lo23 == expected[23]
    assert g23['all_literal_rows_reached'] == complete
    assert not require_full or complete, (lo23,expected[23])
    reached = dict(expected)
    reached[23] = lo23
    lower = sum(reached.values())
    out = dict(schema='11d-frozen-source-null-flat-matter-all-grades-v1',
               input_sha256={k:sha(p) for k,p in paths.items()},
               reachable_null_flat_matter_lower_bound_by_grade_regular_PBW=reached,
               strict_null_flat_target_rank_by_grade_regular_PBW=expected,
               reachable_null_flat_matter_rank_interval_regular_PBW=[lower,cap],
               strict_null_flat_matter_entirely_reached=complete,
               exponent_one_factors_lower_bound=lower)
    if complete:
        out.update(normal_thickening_matter_image='q^(n-1) times the whole strict reduced flat matter space, n>=1',
                   exact_strict_exponent_one_direct_summand=cap,
                   positive_smith_multiset='literal precursor positive factors plus the strict exponent-one summand',
                   scope='Central-module decomposition on the smooth normal DVR. Not a right-PBW splitting, global vertex statement or polynomial off-shell K.')
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('results',type=Path)
    ap.add_argument('grade23',type=Path)
    ap.add_argument('--require-full',action='store_true')
    a = ap.parse_args()
    print(json.dumps(verify(a.results,a.grade23,a.require_full),indent=2,sort_keys=True))


if __name__ == '__main__':
    main()
