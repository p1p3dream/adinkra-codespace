#!/usr/bin/env python3
"""Audit the grade-23 first-normal bound and conditionally seal its receiving row."""

import argparse
import json
from pathlib import Path

from verify_descendant_prolongation_certificate import sha


def verify(results, precursor, receiver):
    d = results/'physical-dual-typed-first-local-gauge-20261119'
    paths = dict(g23=precursor,
                 prior=d/'frozen-null-g27-literal-normal-tiles-20261119'/'sealed.json',
                 grade25=d/'frozen-null-g25-literal-source-20261119'/'normal-tile-lower-bound.json',
                 strict=d/'frozen-strict-normal-elementary-divisors.json',
                 first=d/'frozen-source-first-weighted-normal-tiles.json')
    g23, prior, g25, strict, first = [json.loads(p.read_text()) for p in paths.values()]
    assert g23['grade'] == 23 and strict['normal_exponent_two_or_higher_multiplicity'] == 0
    fl = g23['reachable_flat_matter_rank_lower_bound_regular_PBW']
    assert 0 <= fl <= g23['reachable_flat_matter_rank_upper_bound_regular_PBW'] == 4004*65536
    assert g23['all_literal_rows_reached'] == (fl == 4004*65536)
    assert prior['literal_grade27_precursor_rank_on_regular_PBW'] == 11389*65536
    assert first['precursor_grade31_exact_rank'] == 81*65536
    old = prior['weighted_prefixes']
    unit19ceiling = 297350144*256
    reached = 0
    if receiver is not None:
        g19 = json.loads(receiver.read_text())
        paths['g19'] = receiver
        assert g19['grade'] == 19 and g19['full_literal_target_dimension_minimal_active_column']*256 == unit19ceiling
        assert g19['reachable_flat_matter_rank_upper_bound_regular_PBW'] == 0
        reached = g19['rank_lower_bound_minimal_active_column']*256
        assert 0 <= reached <= unit19ceiling
        assert g19['all_literal_rows_reached'] == (reached == unit19ceiling)
    accumulated = g25['accounted_exponent_one_factors_lower_bound']+fl
    closed = reached == unit19ceiling and g23['all_literal_rows_reached']
    out = dict(schema='11d-frozen-literal-grade23-first-normal-v1',
               input_sha256={k:sha(p) for k,p in paths.items()},
               exponent_one_tile_23_to_19_projected_rank_interval=[fl,4004*65536],
               exponent_one_tile_23_to_19_rank_interval=[fl,4004*65536+unit19ceiling-reached],
               fourth_residue_zero_row_complete=closed,
               accounted_exponent_one_factors_lower_bound=accumulated)
    if closed:
        out.update(exponent_one_tile_23_to_19=fl,
                   exponent_two_tiles={'27_to_19':0}, exponent_three_tiles={'31_to_19':0},
                   exponent_four_tiles={'35_to_19':0},
                   weighted_prefixes=dict(beta_minus20_alpha_minus20=reached,
                                          beta_minus20_alpha_minus24=reached+old['beta_minus24_alpha_minus24']+fl,
                                          beta_minus20_alpha_minus28=reached+old['beta_minus24_alpha_minus28']+fl,
                                          beta_minus20_alpha_minus32=reached+old['beta_minus24_alpha_minus32']+fl,
                                          beta_minus20_alpha_minus36=reached+old['beta_minus24_alpha_minus36']+fl))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('results',type=Path)
    ap.add_argument('grade23',type=Path)
    ap.add_argument('--grade19',type=Path)
    a = ap.parse_args()
    print(json.dumps(verify(a.results,a.grade23,a.grade19),indent=2,sort_keys=True))


if __name__ == '__main__':
    main()
