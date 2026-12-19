#!/usr/bin/env python3
"""Exact P04 affine fit to hook and spatial form11 A-A requirements."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from functools import reduce
from math import lcm
from pathlib import Path

import p04_aux_all11_gauge_separator_screen as extra
import p04_aux_mixed_gauge_linear_screen as six
from verify_p04_first_slice_rank import rref

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "new_fermion1408_old_affine_two_block.json"
ACTIVE = {f"form{k}" for k in range(6)} | {f"hook{k}" for k in range(1, 6)}
TARGET = [Fraction(-17, 9720), Fraction(-1, 540), Fraction(0), Fraction(0)]


def main():
    saved = json.loads((BASE / "all11_gauge_solution.json").read_text())
    raw = json.loads(six.FROZEN.read_text())
    frozen = [Fraction(int(x), 32) for g in raw["groups"]
              for x in g["frozen_numerator_coordinates"]]
    cols = [[Fraction(x) for g in raw["groups"] for x in g[field]]
            for field in ("gauge_left_coordinates", "gauge_right_coordinates")]
    labels = ["gauge_left", "gauge_right"]
    blocks = {}
    for name, rel in six.FILES + [(name, rel) for name, _, rel in extra.FILES]:
        if name not in ACTIVE:
            continue
        report = json.loads((ROOT / rel).read_text())
        start = len(cols)
        for q in range(report["candidate_compositions"]):
            cols.append([Fraction(x) for g in report["groups"]
                         for x in g["candidate_coordinates"][q]])
            labels.append(f"{name}:{q}")
        blocks[name] = [start, len(cols)]
    assert len(cols) == 114
    assert len(range(*blocks["hook2"])) == 4
    rows = [[c[i] for c in cols] for i in range(37)]
    rhs = list(frozen)
    selected = saved["selected_independent_row_indices"]
    for index in selected:
        if index < 37:
            continue
        alpha, beta, eps, u, spin = saved["first_534_unsym_descriptors"][index - 37]
        row = six.candidate_row(alpha, beta, eps, u, spin)
        for name, rank, _ in extra.FILES:
            row.extend(extra.form_values(rank, alpha, beta, eps, u, spin)
                       if name.startswith("form") else
                       extra.hook_values(rank, alpha, beta, eps, u, spin))
        # Reconstruct the all-11 column labels, then take only active columns.
        full_labels = ["gauge_left", "gauge_right"]
        for name, rel in six.FILES + [(name, rel) for name, _, rel in extra.FILES]:
            report = json.loads((ROOT / rel).read_text())
            full_labels.extend(f"{name}:{q}" for q in range(report["candidate_compositions"]))
        by_label = dict(zip(full_labels, row))
        rows.append([Fraction(by_label[label]) for label in labels])
        rhs.append(Fraction(0))
    assert len(rows) == 46
    for j, k in enumerate(range(*blocks["hook2"])):
        rows.append([Fraction(i == k) for i in range(len(cols))])
        rhs.append(TARGET[j])
    form1_start = blocks["form1"][0]
    form1_diagonal_functional = [-1, 1, 1, 1, 1, -1]
    row = [Fraction(0)] * len(cols)
    for q, value in enumerate(form1_diagonal_functional):
        row[form1_start + q] = value
    rows.append(row)
    rhs.append(Fraction(1))
    reduced, pivots = rref([row + [b] for row, b in zip(rows, rhs)], len(cols) + 1)
    assert len(cols) not in pivots
    coeff = [Fraction(0)] * len(cols)
    for i, pivot in enumerate(pivots):
        coeff[pivot] = reduced[i][-1]
    assert all(sum(a * b for a, b in zip(row, coeff)) == target
               for row, target in zip(rows, rhs))
    denominator = reduce(lcm, (x.denominator for x in coeff), 1)
    per = {}
    for name in ACTIVE:
        start, end = blocks[name]
        xnum = 1 if name.startswith("hook") else 2
        width = (end - start) // xnum
        matrix = [coeff[start + i * width:start + (i + 1) * width]
                  for i in range(xnum)]
        per[name] = [[str(x) for x in row] for row in matrix]
    result = {
        "passed": True,
        "selected_affine_equations": 46,
        "fixed_hook_coefficient_equations": 4,
        "fixed_spatial_form11_X0_AA_diagonal_equation": "-a0+a1+a2+a3+a4-a5=1",
        "exact_augmented_rank": len(pivots),
        "candidate_columns": len(cols),
        "common_denominator": denominator,
        "gauge_coefficients": [str(x) for x in coeff[:2]],
        "per_irrep": per,
        "hook429_coefficients": per["hook2"][0],
        "all_fifty_one_exact_equations_verified": True,
        "scope": "Concrete exact 114-column all-eleven-irrep fit of 37 old-old plus 9 selected unsym gauge equations, four hook coefficients and one spatial form11-X0 A-A diagonal. Full e0 gauge descent, other A-A blocks, factorization/copy count and global covariance remain to be checked.",
        "input_sha256": {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
                         for path in (BASE / "all11_gauge_solution.json", six.FROZEN)},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(len(pivots), denominator, per["hook2"])


if __name__ == "__main__":
    main()
