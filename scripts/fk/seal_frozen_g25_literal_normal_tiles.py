#!/usr/bin/env python3
"""Bind the grade-25 first-normal lower bound and optionally seal its receiving row."""

import argparse
import json
from pathlib import Path

from verify_descendant_prolongation_certificate import sha


def verify(results, receiver):
    d = results/'physical-dual-typed-first-local-gauge-20261119'
    paths = dict(g25=d/'frozen-null-g25-literal-source-20261119'/'sealed.json',
                 prior=d/'frozen-null-g29-literal-normal-tiles-20261119'/'sealed.json',
                 strict=d/'frozen-strict-normal-elementary-divisors.json',
                 previous_tiles=d/'frozen-null-g27-literal-normal-tiles-20261119'/'sealed.json')
    g25, prior, strict, previous = [json.loads(p.read_text()) for p in paths.values()]
    assert g25['grade'] == 25 and g25['all_literal_rows_reached']
    assert prior['literal_grade29_precursor_rank_on_regular_PBW'] == (729+669)*65536
    assert strict['normal_exponent_two_or_higher_multiplicity'] == 0
    fl = g25['reachable_flat_matter_rank_lower_bound_regular_PBW']
    assert fl == g25['reachable_flat_matter_rank_upper_bound_regular_PBW'] == 4928*65536
    ordinary25 = g25['literal_precursor_exact_rank_regular_PBW']-fl
    assert ordinary25 == prior['weighted_prefixes']['beta_minus26_alpha_minus26']
    unit21ceiling = 143403008*256
    prior_full = prior['weighted_prefixes']['beta_minus26_alpha_minus34']
    reached = 0
    if receiver is not None:
        g21 = json.loads(receiver.read_text())
        paths['g21'] = receiver
        assert g21['grade'] == 21 and g21['full_literal_target_dimension_minimal_active_column']*256 == unit21ceiling
        assert g21['reachable_flat_matter_rank_upper_bound_regular_PBW'] == 0
        reached = g21['rank_lower_bound_minimal_active_column']*256
        assert 0 <= reached <= unit21ceiling
        assert g21['all_literal_rows_reached'] == (reached == unit21ceiling)
    assert previous['exponent_one_tile_27_to_23'] == 140574720
    accounted = 2359296 + prior['exponent_one_tile_29_to_25'] + previous['exponent_one_tile_27_to_23'] + fl
    assert accounted == 494796800
    out = dict(schema='11d-frozen-literal-grade25-first-normal-v1',
               input_sha256={k:sha(p) for k,p in paths.items()},
               exponent_one_tile_25_to_21_projected_exact_rank=fl,
               exponent_one_tile_25_to_21_rank_interval=[fl,fl+unit21ceiling-reached],
               accounted_exponent_one_factors_lower_bound=accounted,
               grade21_receiving_rank_interval=[reached,unit21ceiling],
               third_residue_two_row_complete=reached == unit21ceiling)
    if reached == unit21ceiling:
        out.update(exponent_one_tile_25_to_21=fl,
                   exponent_two_tiles={'29_to_21':0}, exponent_three_tiles={'33_to_21':0},
                   weighted_prefixes=dict(beta_minus22_alpha_minus22=reached,
                                          beta_minus22_alpha_minus26=reached+ordinary25+fl,
                                          beta_minus22_alpha_minus30=reached+prior_full+fl,
                                          beta_minus22_alpha_minus34=reached+prior_full+fl))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('results',type=Path)
    ap.add_argument('--grade21',type=Path)
    a = ap.parse_args()
    print(json.dumps(verify(a.results,a.grade21),indent=2,sort_keys=True))


if __name__ == '__main__':
    main()
