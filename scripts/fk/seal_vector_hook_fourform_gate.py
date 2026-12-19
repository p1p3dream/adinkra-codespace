#!/usr/bin/env python3
"""Bind GPU hook results, leading closed-four-form exclusion, and next Hom inventory."""

import hashlib
import json
import struct
import sys
from collections import Counter
from itertools import combinations, permutations, product
from math import prod
from pathlib import Path

from eq40_nonzero_h_canary import LAYOUT, ROOT, SOURCE, permutation

BASE = ROOT / "results/fk_eq40_20261031"
GPU = BASE / "vector-hook-gpu"
CU = ROOT / "cuda/fk_vector_gradient_hook_variance_v1.cu"
HOM = BASE / "first-jet-threeform-hom.json"
GAUGE = BASE / "eq40-vector-gradient-leading-obstruction.json"
OUT = BASE / "vector-hook-fourform-gate.json"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def packed_gamma():
    raw = SOURCE.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == LAYOUT["sha256"]
    offset = 8 + 2 * 1024 * 8
    packed = struct.pack("384b", *((row + 1) * sign for a in range(12)
                                  for row, sign in permutation(raw[
                                      offset + a * 1024:offset + (a + 1) * 1024])))
    assert hashlib.sha256(packed).hexdigest() == (
        "4981725b3d061cf692aab784d3173be06efc1bcc2fffa81bb609f94e4fceb4bd")
    return packed


def weight_product(a, b):
    result = Counter()
    for x, dx in a.items():
        for y, dy in b.items():
            result[tuple(u + v for u, v in zip(x, y))] += dx * dy
    return result


def wedge_weights(weights, degree):
    return Counter(tuple(map(sum, zip(*subset)))
                   for subset in combinations(weights, degree))


def multiplicity(character, highest):
    rho = (9, 7, 5, 3, 1)
    total = 0
    for order in permutations(range(5)):
        parity = (-1)**sum(order[i] > order[j] for i in range(5) for j in range(i + 1, 5))
        for signs in product((-1, 1), repeat=5):
            weight = tuple(highest[i] + rho[i] - signs[i] * rho[order[i]]
                           for i in range(5))
            total += parity * prod(signs) * character[weight]
    return total


def inventory():
    v = [(0,) * 5] + [tuple(2 * sign * (i == j) for i in range(5))
                       for j in range(5) for sign in (-1, 1)]
    s = list(product((-1, 1), repeat=5))
    h = weight_product(Counter(v), Counter(s)) - Counter(s)
    assert sum(h.values()) == 320
    target = (2, 2, 2, 0, 0)
    hd = weight_product(h, Counter(s))
    lam3s = wedge_weights(s, 3)
    assert sum(lam3s.values()) == 4960
    assert multiplicity(hd, target) == 1
    assert multiplicity(wedge_weights(s, 2), target) == 1
    h_a = weight_product(h, wedge_weights(v, 3))
    channels = {
        "00001": multiplicity(h_a, (1, 1, 1, 1, 1)),
        "10001": multiplicity(h_a, (3, 1, 1, 1, 1)),
        "01001": multiplicity(h_a, (3, 3, 1, 1, 1)),
        "00101": multiplicity(h_a, (3, 3, 3, 1, 1)),
    }
    assert list(channels.values()) == [1, 2, 2, 1]
    counts = [
        multiplicity(weight_product(h, lam3s), target),
        multiplicity(weight_product(hd, Counter(v)), target),
        multiplicity(wedge_weights(s, 2), target),
        multiplicity(Counter(v), target),
    ]
    assert counts == [4, 3, 1, 0]
    return dict(zip(("H_D3", "H_pD", "Psi_D2", "Psi_p"), counts)), channels


def main():
    packed = packed_gamma()
    if len(sys.argv) == 3 and sys.argv[1] == "--export-gamma":
        Path(sys.argv[2]).write_bytes(packed)
        return
    assert len(sys.argv) == 1
    hom, gauge = [json.loads(p.read_text()) for p in (HOM, GAUGE)]
    assert hom["hom_S_tensor_Hhat_to_Lambda3_dimension"] == 1
    assert gauge["dual_spinor_projector_trial"]["component_metric_gauge_match_all_eleven_columns"]
    assert gauge["dual_spinor_projector_trial"]["conditional_eq40_witness_for_time_parameter"] == "-1/88"
    assert digest(CU) == "18b8e3f4ad3ca418c7e5c9cc758263d837925d1526cef54902bc997850312fce"
    normal = (GPU / "normal.txt").read_bytes()
    modes = ("normal", "replay", "memcheck", "racecheck", "synccheck")
    assert all((GPU / f"{mode}.txt").read_bytes() == normal for mode in modes)
    for mode in ("memcheck", "synccheck"):
        assert "ERROR SUMMARY: 0 errors" in (GPU / f"{mode}.log").read_text()
    assert "0 hazards displayed (0 errors, 0 warnings)" in (GPU / "racecheck.log").read_text()
    rows = [list(map(int, row.split())) for row in normal.decode().splitlines()]
    expected = [[0, 2, 212960, 82720], [0, 5, 1788864, 1049664],
                [1, 2, 212960, 0], [1, 5, 1788864, 0],
                [2, 2, 212960, 7520], [2, 5, 1788864, 95424]]
    assert rows == expected
    counts, channels = inventory()
    report = {
        "schema": "fk-vector-hook-fourform-gate-v1",
        "passed": True,
        "device": "RTX 4090 / 590.48.01, sm_89",
        "compiled_probe_sha256": "b84ab6206696e2c69378741ff3ce3ce1562e9d1d09ba2a8ec60a38789f48bb38",
        "packed_gamma_input_sha256": "4981725b3d061cf692aab784d3173be06efc1bcc2fffa81bb609f94e4fceb4bd",
        "cuda_rows_mode_degree_checked_nonzero": rows,
        "device_entries_total": sum(row[2] for row in rows),
        "byte_identical_modes": list(modes),
        "matched_relative_variance_vector_trial_annihilated_by_X2_X5": True,
        "proof_of_hook_coverage": "The bare D Xi contribution is zero by the literal symmetric bilinear and translation projection checks. The GPU checks all 32 input spinor columns for each tensor output and vector parameter in each mode. The trace/exterior summands share the exact signed-permutation support, so one signed entry covers the complete spinor output column. Every matched-variance hook projection of the correction vanishes before PBW reduction.",
        "first_closed_fourform_symbol": {
            "grading": "weight(H)=0, weight(Psi)=weight(D)=1, weight(p)=2; target weight 3",
            "koszul": "For eps=p wedge and h=sum_a iota_a d/dp_a, eps h + h eps = 11 + r - k at momentum degree r and form degree k. The momentum-degree-zero closed terms are zero. The Dp block of a closed 4-form factors through the constant-in-p one-D potential A=h G/8.",
            "complete_candidate_H_pD_dim": 1,
            "complete_closed_candidate_Psi_dim": 0,
            "matched_variance_vector_curl_kernel_dim": 0,
            "witness": "-1/88 coefficient of p_0 D_16 D_0 Xi^0 in (d P40 K)_0123",
        },
        "next_hom_inventory_weight3_potential_weight5_curvature": {
            "counts": counts,
            "sum": sum(counts.values()),
            "spinor_channel_multiplicity_in_H_tensor_A3": channels,
            "boundary": "Character multiplicities only. The eight higher-band potential channels are not yet joined through the equivariant coefficient and gauge equations.",
        },
        "boundary": "The matched relative-variance vector trial has metric and X hook descent, not certification as full physical K. The leading exclusion assumes that trial must descend and only H and independent Psi are available at the specified grading. No higher-band physical adapter or full 77-column decision is claimed.",
        "file_sha256": {str(path.relative_to(ROOT)): digest(path) for path in (
            CU, HOM, GAUGE, Path(__file__),
            *(GPU / f"{mode}.txt" for mode in modes),
            *(GPU / f"{mode}.log" for mode in ("memcheck", "racecheck", "synccheck")),
        )},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(digest(OUT))


if __name__ == "__main__":
    main()
