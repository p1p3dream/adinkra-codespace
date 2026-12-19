#!/usr/bin/env python3
"""Check the finite-band and full PBW dimensions, not a numerical rank."""
import json
from math import comb


def words(degrees):
    return sum(comb(32, k) for k in degrees)


def possible_after(degrees, max_left_word):
    """Left-multiply by a word of the stated parity and at most that size."""
    return {
        k + step for k in degrees
        for step in range(-max_left_word, max_left_word + 1, 2)
        if 0 <= k + step <= 32
    }


frame_degrees = set(range(0, 17, 2))
metric_degrees = possible_after(frame_degrees, 1)
three_form_degrees = possible_after(frame_degrees, 3)
assert metric_degrees == set(range(1, 18, 2))
assert three_form_degrees == set(range(1, 20, 2))
source = 320 * words(frame_degrees)
metric = 66 * words(metric_degrees)
three_form = 165 * words(three_form_degrees)
limited = source - metric - three_form
assert limited == 3737292416

all_words = words(range(33))
assert all_words == 2**32
full = (321 - 66 - 165) * all_words
assert full == 386547056640
print(json.dumps({
    "schema": "11d-frozen-ordinary-potential-invisible-dimension-bounds-v1",
    "field": "Q(i)(p_0,...,p_10)",
    "pure_H_finite_band": {
        "H_D_degrees": sorted(frame_degrees),
        "metric_D_degrees": sorted(metric_degrees),
        "A3_D_degrees": sorted(three_form_degrees),
        "H_domain_dimension": source,
        "metric_equations_upper_bound": metric,
        "A3_equations_upper_bound": three_form,
        "potential_invisible_dimension_lower_bound": limited
    },
    "full_PBW_potential_invisible_dimension_lower_bound": full,
    "scope": "Potential-invisible source shifts modulo ordinary vector gauges; not polarizations"
}, indent=2))
