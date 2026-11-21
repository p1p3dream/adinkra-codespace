#!/usr/bin/env python3
"""Exact B4 Weyl-alternating character bounds for strict-source residual rows."""

from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/direct_splitting_grade14_strict_source_character_20261031/receipt.json"
RHO = (7, 5, 3, 1)  # doubled B4 rho


def weights_exterior(k):
    vector = [(0, 0, 0, 0)] + [tuple(2 * sign if j == i else 0 for j in range(4))
                                    for i in range(4) for sign in (1, -1)]
    return Counter(tuple(sum(vector[i][j] for i in choice) for j in range(4))
                   for choice in itertools.combinations(range(9), k))


def symmetric_tracefree():
    vector = [(0, 0, 0, 0)] + [tuple(2 * sign if j == i else 0 for j in range(4))
                                    for i in range(4) for sign in (1, -1)]
    out = Counter(tuple(vector[a][j] + vector[b][j] for j in range(4))
                  for a in range(9) for b in range(a, 9))
    out[(0, 0, 0, 0)] -= 1
    return out


def multiplicity(highest_a, weight_b, highest_target):
    result = 0
    for permutation in itertools.permutations(range(4)):
        inversions = sum(permutation[i] > permutation[j]
                         for i in range(4) for j in range(i + 1, 4))
        for signs in itertools.product((1, -1), repeat=4):
            shifted = tuple(signs[i] * (highest_target[permutation[i]] + RHO[permutation[i]])
                            - (highest_a[i] + RHO[i]) for i in range(4))
            parity = inversions + sum(sign < 0 for sign in signs)
            result += (-1 if parity & 1 else 1) * weight_b[shifted]
    return result


def tensor_weights(a, b):
    out = Counter()
    for weight_a, count_a in a.items():
        for weight_b, count_b in b.items():
            out[tuple(weight_a[i] + weight_b[i] for i in range(4))] += count_a * count_b
    return out


def main():
    w9 = weights_exterior(1)
    w84 = weights_exterior(3)
    w44 = symmetric_tracefree()
    if (sum(w9.values()), sum(w84.values()), sum(w44.values())) != (9, 84, 44):
        raise AssertionError("B4 weight characters")
    spinor16 = (1, 1, 1, 1)
    vector_spinor128 = (3, 1, 1, 1)
    exotic672 = (3, 3, 3, 3)
    output = {
        "672_in_128_tensor_84": multiplicity(vector_spinor128, w84, exotic672),
        "672_in_128_tensor_44": multiplicity(vector_spinor128, w44, exotic672),
        "672_in_16_tensor_84": multiplicity(spinor16, w84, exotic672),
        "672_in_16_tensor_44": multiplicity(spinor16, w44, exotic672),
        "16_in_128_tensor_9": multiplicity(vector_spinor128, w9, spinor16),
        "16_in_16_tensor_9_tensor_44": multiplicity(
            spinor16, tensor_weights(w9, w44), spinor16),
        "16_in_16_tensor_9_tensor_84": multiplicity(
            spinor16, tensor_weights(w9, w84), spinor16),
    }
    if output != {"672_in_128_tensor_84": 1, "672_in_128_tensor_44": 0,
                  "672_in_16_tensor_84": 0, "672_in_16_tensor_44": 0,
                  "16_in_128_tensor_9": 1,
                  "16_in_16_tensor_9_tensor_44": 1,
                  "16_in_16_tensor_9_tensor_84": 2}:
        raise AssertionError("strict source target multiplicity")
    result = {
        "schema": "direct-splitting-grade14-strict-source-B4-character-v1",
        "passed": True,
        "doubled_highest_weights": {"16": spinor16, "128": vector_spinor128,
                                     "672": exotic672},
        "weight_character_dimensions": {"9": 9, "44": 44, "84": 84},
        "weyl_group_terms_per_product": 384,
        "multiplicities": output,
        "m_sigma_target_16_multiplicity": 1,
        "transverse_radical_N1_source_16_multiplicity": 3,
        "n_old_target_16_multiplicity_per_672_charge_sign": 1,
        "n_old_target_16_multiplicity_after_odd_N_pairing": 1,
        "boundary": "Exact B4 characters and q+/- pairing only. Source map coefficients, normalization and full N/M residuals are separate.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "multiplicities": output,
                      "receipt": str(OUT.relative_to(ROOT))}))


if __name__ == "__main__":
    main()
