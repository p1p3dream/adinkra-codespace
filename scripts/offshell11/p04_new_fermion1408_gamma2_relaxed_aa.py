#!/usr/bin/env python3
"""Exact hook A-A screen for the extra return-compatible gamma2 source line."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

from p04_aux429_projector import H
from p04_new_fermion1408_gamma2_aa_span import (
    COORDS, NEW_COEFF, add_row, old_target, reduce_mod_gauge,
)
from p04_new_fermion1408_hook3_form1_gauge_rank import source_maps
from p04_new_fermion1408_hook_aa_residual import gauge_basis
from p04_new_fermion1408_hook_fixed_rank import projected_hook_basis, return_full

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "new_fermion1408_gamma2_relaxed_aa.json"
E = [Fraction(-8, 7), Fraction(36, 35), Fraction(0)]


def main():
    gauge = np.zeros((605, 1024), dtype=np.int64)
    old_x = np.zeros((605, 352), dtype=np.int64)
    for epsilon in range(32):
        for row, key in enumerate(COORDS):
            for beta, value in H(*key, 0, epsilon).items():
                gauge[row, epsilon * 32 + beta] = value
    for field in range(352):
        v, spin = divmod(field, 32)
        for row, key in enumerate(COORDS):
            old_x[row, field] = H(*key, v, spin).get(0, 0)
    basis = gauge_basis(gauge)
    relation = {}
    witnesses = []
    scanned = 0
    for source_index, triple in enumerate(COORDS):
        hook = projected_hook_basis(*triple)
        h1, h2, h3, _ = source_maps(hook, {})
        maps = [h1, h2, h3]
        old = old_target(hook, old_x)
        path_targets = []
        for coeff in list(NEW_COEFF) + [E]:
            w = {key: sum(coeff[j] * maps[j].get(key, 0) for j in range(3))
                 for key in set().union(*(set(x) for x in maps))}
            path_targets.append(return_full({k: v for k, v in w.items() if v}))
        reduced = [reduce_mod_gauge(x, basis)
                   for x in [old] + path_targets + [hook]]
        for target_index in sorted(set().union(*(set(x) for x in reduced))):
            row = tuple(x.get(target_index, 0) for x in reduced[:5]) + (
                -reduced[5].get(target_index, 0),)
            if any(row):
                scanned += 1
                if add_row(relation, row):
                    witnesses.append({
                        "source_index": source_index, "source_hook_coord": list(triple),
                        "target_index": target_index,
                        "target_hook_coord": list(COORDS[target_index]),
                        "old_U_M_V_E_negative_identity": [str(x) for x in row],
                    })
        if len(relation) == 6:
            break
    assert len(relation) == 5
    assert sorted(relation) == [0, 1, 2, 3, 5]
    relation_kernel = [Fraction(0), Fraction(0), Fraction(-72, 7),
                       Fraction(0), Fraction(1), Fraction(0)]
    assert all(sum(row[j] * relation_kernel[j] for j in range(6)) == 0
               for row in relation.values())
    result = {
        "passed": True,
        "momentum": "e0", "charge_pair": [0, 0],
        "extra_composite_gauge_kernel_line_E": [str(x) for x in E] + ["1", "0", "0", "0"],
        "quotient_rows_scanned": scanned,
        "pure_hook_source_columns_scanned": len(COORDS),
        "exact_relation_rank": len(relation),
        "exact_relation_pivot_columns": sorted(relation),
        "unique_relation_kernel_old_U_M_V_E_negative_identity": [str(x) for x in relation_kernel],
        "frozen_old_column_independent_of_four_new_paths_and_identity": True,
        "rank_witnesses": witnesses,
        "scope": "Fixed pair00 hook A-A screen adding the one extra source line that is hook-return gauge-compatible but not strict source-zero. No full W gauge graph or full charge closure is claimed.",
        "input_sha256": {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
                         for path in (BASE / "new_fermion1408_gamma2_aa_span.json",
                                      BASE / "new_fermion1408_gamma2_completeness.json")},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(len(relation), scanned, witnesses)


if __name__ == "__main__":
    main()
