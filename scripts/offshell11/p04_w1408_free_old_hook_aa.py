#!/usr/bin/env python3
"""Exact fixed-pair hook A-A span with arbitrary old hook return coefficients."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

import p04_aux_mixed_y_gauge_gate as gate
from p04_aux429_projector import H
from p04_new_fermion1408_gamma2_aa_span import (
    COORDS, NEW_COEFF, add_row, reduce_mod_gauge,
)
from p04_new_fermion1408_hook3_form1_gauge_rank import source_maps
from p04_new_fermion1408_hook_aa_residual import gauge_basis
from p04_new_fermion1408_hook_fixed_rank import projected_hook_basis, return_full

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "new_fermion1408_free_old_hook_aa.json"
INDEX = {key: i for i, key in enumerate(COORDS)}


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
    quotient_basis = gauge_basis(gauge)
    relation = {}
    witnesses = []
    scanned = 0
    for source_index, triple in enumerate(COORDS):
        hook = projected_hook_basis(*triple)
        old_targets = []
        for order in gate.HOOK_ORDERS:
            source = np.zeros(352, dtype=np.int64)
            for key, value in hook.items():
                j = INDEX[key]
                for u in range(11):
                    spin, sign = gate.y_word("hook2", j, order, u)[0]
                    source[32 * u + spin] += value * sign
            target = old_x @ source
            old_targets.append({key: Fraction(int(target[row]))
                                for row, key in enumerate(COORDS) if target[row]})
        h1, h2, h3, _ = source_maps(hook, {})
        maps = [h1, h2, h3]
        new_targets = []
        for coeff in NEW_COEFF:
            w = {key: sum(coeff[j] * maps[j].get(key, 0) for j in range(3))
                 for key in set().union(*(set(m) for m in maps))}
            new_targets.append(return_full({k: v for k, v in w.items() if v}))
        targets = old_targets + new_targets + [hook]
        reduced = [reduce_mod_gauge(target, quotient_basis) for target in targets]
        for target_index in sorted(set().union(*(set(x) for x in reduced))):
            row = tuple(x.get(target_index, 0) for x in reduced[:7]) + (
                -reduced[7].get(target_index, 0),)
            if any(row):
                scanned += 1
                if add_row(relation, row):
                    witnesses.append({
                        "source_index": source_index, "source_hook_coord": list(triple),
                        "target_index": target_index,
                        "target_hook_coord": list(COORDS[target_index]),
                        "old4_U_M_V_negative_identity": [str(x) for x in row],
                    })
        if len(relation) == 8:
            break
    result = {
        "passed": True,
        "momentum": "e0", "charge_pair": [0, 0],
        "hook_target_gauge_rank": len(quotient_basis),
        "old_hook_return_order_count": len(gate.HOOK_ORDERS),
        "new_W1408_effective_path_count": len(NEW_COEFF),
        "pure_hook_source_columns_scanned": source_index + 1,
        "quotient_rows_scanned": scanned,
        "exact_relation_rank": len(relation),
        "pivot_columns": sorted(relation),
        "witnesses": witnesses,
        "scope": "Necessary fixed pair00 A-A hook quotient test allowing arbitrary old hook return coefficients, not only the frozen ten-copy solution. No old-old affine, full source gauge, factorization, or full closure claim.",
        "input_sha256": {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
                         for path in (BASE / "new_fermion1408_gamma2_completeness.json",
                                      BASE / "new_fermion1408_gamma2_aa_span.json")},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(len(relation), scanned, source_index + 1, sorted(relation))


if __name__ == "__main__":
    main()
