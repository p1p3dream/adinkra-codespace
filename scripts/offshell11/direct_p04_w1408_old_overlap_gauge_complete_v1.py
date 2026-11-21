#!/usr/bin/env python3
"""Exhaust the old gauge triples on the selected W1408 overlap kernel."""

import hashlib
import json
import time
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

import p04_aux_mixed_y_gauge_gate as gate
from direct_p04_w1408_old_overlap_gauge_selected_v1 import MAPS, nullspace
from direct_p04_w1408_raw_source_hom_span_v1 import source
from direct_p04_w1408_source_old_overlap_kernel_v1 import KERNEL
from direct_p04_w320_w1408_corrected_selected_basis_v1 import basis_columns

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
SPAN = BASE / "w1408_raw_source_hom_span_v1.json"
SELECTED = BASE / "w1408_old_overlap_gauge_selected_v1.json"
OUT = BASE / "w1408_old_overlap_gauge_complete_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    span = json.loads(SPAN.read_text())
    selected = json.loads(SELECTED.read_text())
    assert span["passed"] and selected["passed"]
    assert selected["old_overlap_source_maps"] == [list(item) for item in MAPS]
    _, kernel = nullspace(
        [[int(value) if "/" not in value else __import__("fractions").Fraction(value)
          for value in item["row"]] for item in selected["selected_rows"]],
        len(MAPS),
    )
    assert len(kernel) == 3
    columns = basis_columns(span)
    orders = {
        name: [order for source_name, copy, order, mode in columns
               if source_name == name and copy == 0 and mode == 0]
        for name in KERNEL
    }
    assert all(len(orders[name]) == len(KERNEL[name]) for name in KERNEL)

    @lru_cache(maxsize=None)
    def response(name, index, alpha):
        out = defaultdict(int)
        for coefficient, order in zip(KERNEL[name], orders[name]):
            if not coefficient:
                continue
            image = source(name, [(index, 1)], alpha, order)
            for coordinate, value in image.items():
                scaled = 180 * coefficient * value
                assert scaled.denominator == 1
                out[coordinate] += int(scaled)
        return tuple((coordinate, value) for coordinate, value in out.items()
                     if value)

    # The selected exact rank is six, so full gauge descent is equivalent to
    # vanishing of these three candidate maps on all 32^3 old gauge triples.
    nonzero_maps = [
        [(MAPS[i][0], MAPS[i][1], int(weight))
         for i, weight in enumerate(vector) if weight]
        for vector in kernel
    ]
    assert all(weight.denominator == 1 for vector in kernel for weight in vector)
    counts = [0, 0, 0]
    max_support = [0, 0, 0]
    first_failures = [None, None, None]
    started = time.monotonic()
    for epsilon in range(32):
        for beta in range(32):
            gauge = {name: gate.sources(name, epsilon, beta)
                     for name in {name for group in nonzero_maps
                                  for name, _, _ in group}}
            for alpha in range(32):
                for candidate, group in enumerate(nonzero_maps):
                    out = defaultdict(int)
                    for name, copy, coefficient in group:
                        for source_copy, index, source_weight in gauge[name]:
                            if source_copy != copy:
                                continue
                            for coordinate, value in response(name, index, alpha):
                                out[coordinate] += coefficient * source_weight * value
                    support = sum(value != 0 for value in out.values())
                    max_support[candidate] = max(max_support[candidate], support)
                    counts[candidate] += 1
                    if support and first_failures[candidate] is None:
                        coordinate, value = next((coordinate, value)
                                                 for coordinate, value in out.items()
                                                 if value)
                        first_failures[candidate] = {
                            "old_gauge_triple": [alpha, beta, epsilon],
                            "W1408_coordinate": list(coordinate),
                            "scaled_value": value,
                        }
        if epsilon % 4 == 3:
            print("epsilon", epsilon, "elapsed_s", round(time.monotonic() - started, 1),
                  "cache", response.cache_info().currsize, "failures", first_failures,
                  flush=True)
    assert counts == [32768] * 3
    report = {
        "schema": "direct-p04-w1408-old-overlap-gauge-complete-v1",
        "passed": True,
        "old_gauge_triples_checked_per_candidate": counts,
        "selected_exact_rank": selected["selected_exact_rank"],
        "selected_kernel_basis": selected["selected_kernel_basis"],
        "first_nonzero_gauge_images": first_failures,
        "max_nonzero_support": max_support,
        "full_gauge_kernel_dimension": sum(item is None for item in first_failures),
        "cached_source_generator_charge_images": response.cache_info().currsize,
        "elapsed_seconds": round(time.monotonic() - started, 3),
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SPAN, SELECTED, Path(__file__))},
        "scope": "Exact exhaustion of all 32^3 old gauge charge triples on the three-dimensional selected kernel at p=e0. Integer entries are projected W1408 outputs multiplied by 180. The selected six-row minor proves any globally gauge-null combination lies in this kernel. This tests old gauge descent of these source maps only, not factorization or other arrows.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), report["full_gauge_kernel_dimension"], report["elapsed_seconds"])


if __name__ == "__main__":
    main()
