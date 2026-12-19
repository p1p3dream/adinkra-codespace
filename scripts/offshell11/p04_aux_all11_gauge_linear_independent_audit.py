#!/usr/bin/env python3
"""Independent exact row-rank replay of the all-11 minimal-gauge screen."""

import hashlib
import json
import random
from fractions import Fraction
from pathlib import Path

import p04_aux_mixed_gauge_linear_screen as six
import p04_aux_all11_gauge_separator_screen as added
import p04_aux_mixed_y_gauge_gate as gate
import p04_aux_mixed_y_gauge_independent_audit as dense


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
TARGET = BASE / "all11_gauge_linear_screen.json"
OUT = BASE / "all11_gauge_linear_independent_audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def insert(row, basis):
    values = [Fraction(x) for x in row]
    for pivot, old in sorted(basis.items()):
        z = values[pivot]
        if z:
            values = [a - z * b for a, b in zip(values, old)]
    pivot = next((i for i, v in enumerate(values) if v), None)
    if pivot is None:
        return False
    factor = values[pivot]
    basis[pivot] = [v / factor for v in values]
    return True


def main():
    target = json.loads(TARGET.read_text())
    assert target["passed"] and target["joint_rank"] == target["joint_rank_with_frozen"] == 46
    frozen = json.loads(six.FROZEN.read_text())
    rhs = [Fraction(int(x), 32) for g in frozen["groups"]
           for x in g["frozen_numerator_coordinates"]]
    cols = [[Fraction(x) for g in frozen["groups"] for x in g[field]]
            for field in ("gauge_left_coordinates", "gauge_right_coordinates")]
    specs = [(name, rel) for name, rel in six.FILES] + [(name, rel) for name, _, rel in added.FILES]
    offsets = {}
    for name, relative in specs:
        offsets[name] = len(cols)
        report = json.loads((ROOT / relative).read_text())
        for q in range(report["candidate_compositions"]):
            cols.append([Fraction(x) for g in report["groups"]
                         for x in g["candidate_coordinates"][q]])
    assert len(cols) == 114 and all(len(c) == 37 for c in cols)
    rows = [[col[i] for col in cols] for i in range(37)]
    appended = []
    descriptors = []
    random_source = random.Random(2026103102)
    triples = [(0, 2, 17), (2, 0, 17)] + [tuple(random_source.randrange(32) for _ in range(3))
                                           for _ in range(200)]
    for alpha, beta, eps in triples:
        if alpha == beta:
            continue
        control = gate.vector(alpha, beta, eps)
        positions = [(u, s) for u in range(1, 11) for s in range(32)
                     if control[32 * u + s]]
        for u, s in positions[:3]:
            row = [Fraction(x) for x in six.candidate_row(alpha, beta, eps, u, s)]
            for name, degree, relative in added.FILES:
                block = added.form_values(degree, alpha, beta, eps, u, s) if name.startswith("form") \
                    else added.hook_values(degree, alpha, beta, eps, u, s)
                row += [Fraction(v) for v in block]
            assert len(row) == 114
            appended.append(row)
            descriptors.append((alpha, beta, eps, u, s))
    assert len(appended) == target["unsym_transverse_rows_tested"] == 534

    # Separate exact Gaussian insertion, including frozen RHS as one extra
    # coordinate. No modular inference is needed for the rank verdict.
    plain = {}
    augmented = {}
    for row, value in zip(rows + appended, rhs + [Fraction(0)] * len(appended)):
        insert(row, plain)
        insert(row + [value], augmented)
    assert len(plain) == len(augmented) == 46
    assert target["first_inconsistent_prefix_length"] is None

    # Cross-check selected new-irrep row ABI via independent dense gamma
    # multiplication, including source and return metric signs.
    controls = []
    for row_index in (0, 6):
        alpha, beta, eps, u, s = descriptors[row_index]
        for name, degree, relative in added.FILES:
            n = json.loads((ROOT / relative).read_text())["candidate_compositions"]
            width = 6 if name.startswith("form") else 4
            height = 2 if name.startswith("form") else 1
            assert n == width * height
            for local in (0, n - 1):
                matrix = [[int(i * width + j == local) for j in range(width)]
                          for i in range(height)]
                direct, _ = dense.manual_cell(alpha, beta, eps, u, s, {name: matrix})
                actual = int(appended[row_index][offsets[name] + local])
                assert direct == actual, (row_index, name, local, direct, actual)
                controls.append([row_index, name, local, direct])
    receipt = {
        "schema": "p04-aux-all11-gauge-linear-independent-audit-v1",
        "passed": True,
        "candidate_columns": 114,
        "old_old_rows": 37,
        "unsym_rows": len(appended),
        "exact_plain_rank": len(plain),
        "exact_augmented_rank": len(augmented),
        "dense_gamma_new_irrep_controls": controls,
        "scope": "Exact sampled compatibility for all 11 listed auxiliary irreps under fixed old laws and minimal auxiliary gauge. Consistency of 534 rows is not a full gauge-descent or off-shell proof.",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p)
                         for p in (TARGET, six.FROZEN, dense.SOLUTION)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
