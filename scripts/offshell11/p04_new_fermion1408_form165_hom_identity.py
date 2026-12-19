#!/usr/bin/env python3
"""Exact form165 Hom3 basis and F4 = F1-F2+F3 identity at p=e0."""
from __future__ import annotations

import hashlib
import itertools
import json
from fractions import Fraction
from pathlib import Path

from p04_new_fermion1408_hook3_form1_gauge_rank import source_maps
from p04_new_fermion1408_hook429_probe_v2 import projector
from p04_new_fermion1408_threeform_curvature import raw_curvature

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "new_fermion1408_form165_hom_identity.json"


def components(triple):
    out = {}
    for i in triple:
        a, b = tuple(x for x in triple if x != i)
        seq = (i, a, b)
        sign = (-1) ** sum(seq[j] > seq[k] for j in range(3)
                           for k in range(j + 1, 3))
        out[i, a, b] = sign
    return out


def determinant3(rows):
    a, b, c = rows
    return (a[0] * (b[1] * c[2] - b[2] * c[1])
            - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))


def main():
    witness_cases = [
        ((0, 1, 2), 0, (0, 5, 7)),
        ((0, 1, 2), 0, (3, 9, 19)),
        ((1, 2, 3), 0, (1, 8, 18)),
    ]
    rows = []
    for triple, charge, coordinate in witness_cases:
        maps = source_maps(components(triple), {}, charge)[:3]
        rows.append([m.get(coordinate, 0) for m in maps])
    minor = determinant3(rows)
    assert minor == Fraction(-2, 2025)
    checks = 0
    mutation = False
    for triple in itertools.combinations(range(11), 3):
        form = components(triple)
        for charge in (0, 17, 31):
            f1, f2, f3, _ = source_maps(form, {}, charge)
            combo = {key: f1.get(key, 0) - f2.get(key, 0) + f3.get(key, 0)
                     for key in set(f1) | set(f2) | set(f3)}
            combo = {key: value for key, value in combo.items() if value}
            curvature = projector(raw_curvature({triple: 1}, 0, charge))
            assert combo == curvature
            mutation |= bool(f3)
            checks += 1
    assert checks == 165 * 3 and mutation
    result = {
        "passed": True,
        "momentum": "e0",
        "form165_source_Hom_dimension": 3,
        "three_source_map_independence_rows": [
            {"form_axes": list(triple), "charge": charge,
             "W_coordinate": list(coordinate),
             "values": [str(x) for x in row]}
            for (triple, charge, coordinate), row in zip(witness_cases, rows)
        ],
        "exact_independence_minor": str(minor),
        "all_form_basis_three_charge_F4_identity_checks": checks,
        "identity": "P1408 Gamma^ij (p_cov wedge A3)_ij{}^ab epsilon = F1-F2+F3",
        "F3_sign_mutation_detected": mutation,
        "scope": "Full form165 Hom3 basis and exact curvature identity at p=e0. Gauge source membership and full auxiliary closure are separate.",
        "input_sha256": {
            "curvature": hashlib.sha256((BASE / "new_fermion1408_threeform_curvature.json").read_bytes()).hexdigest()
        },
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(minor, checks)


if __name__ == "__main__":
    main()
