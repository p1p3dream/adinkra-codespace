#!/usr/bin/env python3
"""Separate exact pullback of the ten-pair j4 duals to the frozen 50-space."""

from __future__ import annotations

import hashlib
import itertools
import json
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
OUT = BASE / "theta10_whole50_j4_dual_independent_audit_v1.json"


def fraction(x):
    return Fraction(x[0], x[1])


def rank(rows):
    pivots = {}
    for row in rows:
        a = {j: v for j, v in enumerate(row) if v}
        for j in sorted(pivots):
            factor = a.get(j, 0)
            if factor:
                for k, v in pivots[j].items():
                    new = a.get(k, 0) - factor * v
                    if new:
                        a[k] = new
                    else:
                        a.pop(k, None)
        if a:
            j = min(a)
            factor = a[j]
            pivots[j] = {k: v / factor for k, v in a.items()}
    return len(pivots)


def determinant(a):
    if len(a) == 1:
        return a[0][0]
    return sum((-1) ** j * a[0][j] * determinant([row[:j] + row[j + 1:] for row in a[1:]]) for j in range(len(a)))


def main():
    bindings = {}

    def get(name):
        path = BASE / name
        bindings[str(path.relative_to(ROOT))] = hashlib.sha256(path.read_bytes()).hexdigest()
        d = json.loads(path.read_text())
        assert d.get("passed") is True
        return d

    primary = get("theta10_whole50_j4_dual_pullback.json")
    relation = get("theta10_j0123_lift_relation_basis.json")
    scalar = get("theta10_j2_lift_scalar.json")
    dual_gate = get("theta12_j4_ten_pair_exact.json")
    low = get("theta12_necessary_j012_rank.json")
    source_labels = [tuple(x) for x in relation["source_labels"]]
    assert len(source_labels) == 650 and len(set(source_labels)) == 650
    assert len(relation["correction_labels"]) == 249
    assert len(relation["p0_kernel_vectors"]) == 53
    assert len(relation["fifty_joint_relations"]) == 50
    assert len(relation["p0_kernel_free_columns"]) == 53

    kernel = []
    for vector in relation["p0_kernel_vectors"]:
        sparse = {int(i): fraction(v) for i, v in vector}
        assert len(sparse) == len(vector)
        assert max(sparse) < 650
        kernel.append(sparse)
    free = relation["p0_kernel_free_columns"]
    assert rank([[v.get(j, 0) for j in free] for v in kernel]) == 53

    # Build the two whole-source dual rows directly from the sector receipts.
    duals = [{int(i): fraction(x) for i, x in entry["rows"]} for entry in dual_gate["duals"]]
    assert len(duals) == 2
    assert all(max(d) < 402 for d in duals)
    low_rows = {tuple(label): i for i, label in enumerate(low["target_row_labels"])}
    assert len(low_rows) == 160
    momentum = {}
    branch_groups = sorted({(k, ext, branch) for k, ext, branch, _ in source_labels if k < 5})
    for k, ext, branch in branch_groups:
        for target in (("16", "128") if k < 4 else ("16",)):
            name = f"theta10_momentum_pullback_k{k}_{branch}_j{k}_{target}.json"
            path = BASE / name
            if not path.exists():
                continue
            data = get(name)
            assert data["radical_degree"] == k
            assert data["physical_branch"] == branch
            assert data["target_type"] == target
            momentum[(k, ext, branch, target)] = data

    full = [[Fraction(0) for _ in range(650)] for _ in range(2)]
    for col, (k, ext, branch, copy) in enumerate(source_labels):
        if k < 3:
            for target in ("16", "128"):
                data = momentum.get((k, ext, branch, target))
                if data is None:
                    continue
                response = data["projected_momentum_values_rational_pairs"][copy]
                for t, (real, imaginary) in enumerate(response):
                    for component, z in (("re", real), ("im", imaginary)):
                        row = low_rows[(k, target, t, component)]
                        for i in range(2):
                            full[i][col] += duals[i].get(row, 0) * fraction(z)
        elif k == 3:
            for target, initial in (("16", 0), ("128", 48)):
                response = momentum[(k, ext, branch, target)]["projected_momentum_values_rational_pairs"][copy]
                for t, (real, imaginary) in enumerate(response):
                    row = 160 + 2 * (initial + t)
                    for i in range(2):
                        full[i][col] += duals[i].get(row, 0) * fraction(real)
                        full[i][col] += duals[i].get(row + 1, 0) * fraction(imaginary)
        elif k == 4:
            response = momentum[(k, ext, branch, "16")]["projected_momentum_values_rational_pairs"][copy]
            assert len(response) == 72
            # The ten target coordinates are exact real differences r-(r+36).
            for r in range(10):
                difference = fraction(response[r][0]) - fraction(response[r + 36][0])
                for i in range(2):
                    full[i][col] += duals[i].get(392 + r, 0) * difference
    assert all(any(row) for row in full)
    assert rank(full) == 2

    relations = []
    for vector in relation["fifty_joint_relations"]:
        coeffs = {int(i): fraction(x) for i, x in vector}
        assert len(coeffs) == len(vector) and max(coeffs) < 302
        leading = [Fraction(0)] * 650
        for i, x in coeffs.items():
            if i >= 249:
                for j, value in kernel[i - 249].items():
                    leading[j] += x * value
        relations.append(leading)
    assert rank(relations) == 50

    dual_rows = [[sum(a * b for a, b in zip(row, source)) for source in relations] for row in full]
    assert dual_rows == [[fraction(v) for v in row] for row in primary["dual_responses_on_50"]]
    scalar_rows = [[fraction(v) for v in scalar["scalar_j2_responses_on_50_relation_basis"][i]] for i in (0, 2)]
    assert scalar_rows == [[fraction(v) for v in row] for row in primary["scalar_j2_responses_on_50"]]
    assert rank(dual_rows) == 2
    assert rank(dual_rows + scalar_rows) == 4
    selected = (3, 4, 5, 6)
    four_minor = determinant([[row[i] for i in selected] for row in dual_rows + scalar_rows])
    assert four_minor == Fraction(-3758782580424047450953879828649295740928, 1349700815737339)
    assert [e["relation_index"] for e in scalar["independent_j2_witnesses"]] == [3, 4]
    for i in range(2):
        assert [dual_rows[i][j] for j in (3, 4)] == [fraction(v) for v in dual_gate["duals"][i]["defect_pairings"]]

    result = {
        "schema": "theta10_whole50_j4_dual_independent_audit_v1",
        "passed": True,
        "scope": "Independent exact sector-receipt pullback of two ten-pair j4 duals over all 650 leading channels, contracted with the frozen 50D j0..3-compatible relation basis. Verifies dual rank2 and dual plus j2 scalar rank4. This does not test the remaining j4 target coordinates, higher grades, or full first lift. Physical momentum sectors are hash-bound but not regenerated from original transport here.",
        "leading_channels": 650,
        "correction_channels": 249,
        "p0_kernel_dimension": 53,
        "joint_lower_relation_dimension": 50,
        "momentum_sector_receipts": len(momentum),
        "dual_rank_on_fifty": 2,
        "dual_plus_scalar_rank_on_fifty": 4,
        "remaining_scalar_rank_after_two_duals": 2,
        "four_by_four_minor_columns": selected,
        "four_by_four_minor": [four_minor.numerator, four_minor.denominator],
        "input_sha256": bindings,
    }
    assert not OUT.exists(), OUT
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(hashlib.sha256(OUT.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
