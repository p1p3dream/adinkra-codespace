#!/usr/bin/env python3
"""Exact first positive-valuation source inventory for strict grade-14 head."""

from __future__ import annotations

import hashlib
import itertools
import json
import struct
from collections import Counter
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import vector_grade14_strict_source_character_bound as chars

WEYL = ROOT / "results/direct_splitting_grade14_weyl_20261031"
OUT = ROOT / "results/direct_splitting_grade14_strict_first_valuation_20261031/receipt.json"


def load():
    receipt_blob = (WEYL / "receipt.json").read_bytes()
    receipt = json.loads(receipt_blob)
    if hashlib.sha256(receipt_blob).hexdigest() != "bd202702127f1e69d297eb83c9ce932003e60925fd185b7a3c1f8bbd6aa78b07":
        raise AssertionError("Weyl receipt drift")
    result = []
    for vector in range(11):
        blob = (WEYL / f"physical-vector-{vector:02d}.bin").read_bytes()
        if hashlib.sha256(blob).hexdigest() != receipt["binary_payload_sha256_by_physical_vector"][str(vector)]:
            raise AssertionError("Weyl payload drift")
        magic, version, index, n, denominator, max_degree = struct.unpack_from("<8sIIIII", blob)
        if (magic, version, index, denominator, max_degree) != (b"V14WYL01", 1, vector, 130, 7):
            raise AssertionError("Weyl binary header")
        records = list(struct.iter_unpack("<BIq", blob[28:]))
        if len(records) != n:
            raise AssertionError("Weyl binary count")
        result.append(Counter((degree, (mask & 0xffff).bit_count()) for degree, mask, coefficient in records))
    return result


def lambda_spinor(k):
    spinor = list(itertools.product((-1, 1), repeat=4))
    return Counter(tuple(sum(spinor[i][j] for i in group) for j in range(4))
                   for group in itertools.combinations(range(16), k))


def possible(records, input_degree, exclude=None):
    candidates = []
    for (order, operator_degree), count in records.items():
        if exclude is not None and (order, operator_degree) in exclude:
            continue
        contractions_numerator = operator_degree + input_degree - 2
        if contractions_numerator < 0 or contractions_numerator & 1:
            continue
        contractions = contractions_numerator // 2
        if contractions > min(operator_degree, input_degree):
            continue
        # Each paired radical Clifford contraction carries one factor of s.
        candidates.append((order + contractions, order, operator_degree, contractions, count))
    if not candidates:
        return None
    minimum = min(x[0] for x in candidates)
    return {"valuation_lower_bound": minimum,
            "attaining_record_classes": [list(x) for x in sorted(candidates) if x[0] == minimum]}


def main():
    data = load()
    if len({tuple(sorted(data[v].items())) for v in (0, 2, 3, 4, 5, 7, 8, 9, 10)}) != 1:
        # Complex physical polarization changes counts, so require only the
        # leading radical degree and valuation bounds to agree.
        if any(possible(data[v], 3)["valuation_lower_bound"] != 1
               for v in (0, 2, 3, 4, 5, 7, 8, 9, 10)):
            raise AssertionError("transverse first valuation")
    for v in (0, 2, 3, 4, 5, 7, 8, 9, 10):
        if possible(data[v], 1)["valuation_lower_bound"] != 0:
            raise AssertionError("transverse leading valuation")
    if possible(data[1], 2)["valuation_lower_bound"] != 0:
        raise AssertionError("v1 leading valuation")
    if possible(data[6], 2)["valuation_lower_bound"] != 1:
        raise AssertionError("w1 first valuation")
    w2, w3 = lambda_spinor(2), lambda_spinor(3)
    if (sum(w2.values()), sum(w3.values())) != (120, 560):
        raise AssertionError("radical exterior character dimensions")
    w9 = chars.weights_exterior(1)
    multiplicities = {
        "w1_tensor_K16_N2": chars.multiplicity((3, 1, 1, 1), w2, (1, 1, 1, 1)),
        "transverse9_tensor_44_tensor_Lambda3_16_to16": chars.multiplicity(
            (4, 0, 0, 0), chars.tensor_weights(w9, w3), (1, 1, 1, 1)),
        "transverse9_tensor_84_tensor_Lambda3_16_to16": chars.multiplicity(
            (2, 2, 2, 0), chars.tensor_weights(w9, w3), (1, 1, 1, 1)),
    }
    if multiplicities != {
        "w1_tensor_K16_N2": 2,
        "transverse9_tensor_44_tensor_Lambda3_16_to16": 3,
        "transverse9_tensor_84_tensor_Lambda3_16_to16": 6,
    }:
        raise AssertionError("new source multiplicity")
    result = {
        "schema": "direct-splitting-grade14-strict-first-positive-valuation-inventory-v1",
        "passed": True,
        "formula": "output PBW degree 2 requires c=(operator radical degree+source radical degree-2)/2 contractions; each contraction contributes s^c",
        "leading": {"v1_from_N2": possible(data[1], 2),
                    "transverse_from_N1": possible(data[0], 1),
                    "w1_from_N0": possible(data[6], 0)},
        "positive_candidates": {"transverse_from_N3": possible(data[0], 3),
                                "w1_from_N2": possible(data[6], 2),
                                "v1_from_N2_after_full_odd_zero": possible(
                                    data[1], 2, exclude={(0, 0)})},
        "multiplicities": multiplicities,
        "total_new_source_intertwiners_at_first_positive_valuation": 11,
        "boundary": "Character dimensions and necessary PBW valuation only. No explicit 11 Clebsch maps, constraint-kernel rows, actual transfer rank, Smith lattice, or incoming map is claimed. The v1 N2 order-zero class is separately proven zero on physical128; its next possible nonzero class is order2.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "multiplicities": multiplicities,
                      "receipt": str(OUT.relative_to(ROOT))}))


if __name__ == "__main__":
    main()
