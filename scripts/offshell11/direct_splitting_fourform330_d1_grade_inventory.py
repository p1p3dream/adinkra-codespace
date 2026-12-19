#!/usr/bin/env python3
"""Exact Spin(9) scalar-channel inventory for the Γ4D-constrained 330."""
import hashlib
import itertools
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_first_gate as first
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade18_h3_type768_character as spin9
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/grade_inventory.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    if sha(cd.GAMMA) != cd.GAMMA_SHA:
        raise AssertionError("gamma input drift")
    g, charge, screen = scalar.frame()
    p, n = g[1], g[6]
    blocks = {
        "36_pnH2": charge @ (2 * p @ n - np.eye(32, dtype=np.int64)) @ screen[0] @ screen[1],
        "84_pH3": charge @ p @ screen[0] @ screen[1] @ screen[2],
        "84_nH3": charge @ n @ screen[0] @ screen[1] @ screen[2],
        "126_H4": charge @ screen[0] @ screen[1] @ screen[2] @ screen[3],
    }
    types = {"36_pnH2": (2, 2, 0, 0), "84_pH3": (2, 2, 2, 0),
             "84_nH3": (2, 2, 2, 0), "126_H4": (2, 2, 2, 2)}
    form_characters = {"36_pnH2": spin9.exterior(spin9.VECTOR, 2),
                       "84_pH3": spin9.exterior(spin9.VECTOR, 3),
                       "84_nH3": spin9.exterior(spin9.VECTOR, 3),
                       "126_H4": spin9.exterior(spin9.VECTOR, 4)}
    radical_degree = {"36_pnH2": 1, "84_pH3": 0,
                      "84_nH3": 2, "126_H4": 1}
    physical = first.physical_characters()
    rows = {}
    for name, matrix in blocks.items():
        counts = [int(np.count_nonzero(block)) for block in (
            matrix[:16, :16], matrix[:16, 16:],
            matrix[16:, :16], matrix[16:, 16:])]
        if counts != {0: [0, 0, 0, 16], 1: [0, 16, 16, 0],
                      2: [16, 0, 0, 0]}[radical_degree[name]]:
            raise AssertionError(f"radical block mismatch {name}: {counts}")
        multiplicity = {}
        for degree in range(5):
            radical = spin9.exterior(spin9.SPINOR, degree)
            multiplicity[str(degree)] = {
                physical_name: spin9.multiplicity(spin9.tensor(char, radical), types[name])
                for physical_name, char in physical.items()}
        rows[name] = {"operator_radical_degree": radical_degree[name],
                      "bilinear_block_counts": counts,
                      "scalar_source_multiplicities_by_N": multiplicity,
                      "M_image_type_possible": name.startswith("84"),
                      "N_image_672_reciprocity_by_spectator": {
                          physical_name: spin9.multiplicity(
                              spin9.tensor(char, form_characters[name]), (3, 3, 3, 3))
                          for physical_name, char in physical.items()},
                      "source_N_for_target_N3": 3 - radical_degree[name],
                      "N3_relevant_multiplicity": sum(multiplicity[str(3 - radical_degree[name])].values())}
    assert {name: row["N3_relevant_multiplicity"] for name, row in rows.items()} == {
        "36_pnH2": 2, "84_pH3": 4, "84_nH3": 1, "126_H4": 2}
    assert {name: row["N_image_672_reciprocity_by_spectator"]
            for name, row in rows.items()} == {
        "36_pnH2": {"44": 0, "84": 0, "128": 0},
        "84_pH3": {"44": 0, "84": 0, "128": 1},
        "84_nH3": {"44": 0, "84": 0, "128": 1},
        "126_H4": {"44": 0, "84": 0, "128": 1}}
    report = {
        "schema": "direct-splitting-fourform330-d1-grade-inventory-v1",
        "passed": True,
        "branches": rows,
        "total_scalar_source_multiplicity_by_N": {
            str(n): sum(sum(row["scalar_source_multiplicities_by_N"][str(n)].values())
                        for row in rows.values()) for n in range(5)},
        "N3_scalar_image_candidate_channels": 9,
        "tested_N3_candidate_channels_in_lowtype_receipt": 2,
        "lowtype_receipt": "results/direct_splitting_fourform330_d1_20261031/lowtype.json",
        "boundary": "Exact representation inventory and null Γ4 block count. The nine N3 routes are candidate scalar-image channels, not an image-basis theorem. Their constraint residuals may couple to scalar-source channels of other N grades. No full constrained kernel or physical-head verdict follows.",
        "bindings": {str(cd.GAMMA.relative_to(ROOT)): sha(cd.GAMMA),
                     str((ROOT / 'scripts/offshell11/p06_grade18_h3_type768_character.py').relative_to(ROOT)):
                         sha(ROOT / 'scripts/offshell11/p06_grade18_h3_type768_character.py')},
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "N3_candidate_channels": 9,
                      "source_by_N": report["total_scalar_source_multiplicity_by_N"]}))


if __name__ == "__main__":
    main()
