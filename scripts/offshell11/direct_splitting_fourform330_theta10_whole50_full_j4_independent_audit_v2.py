#!/usr/bin/env python3
"""Independent exact 748-row correction image and whole-50 j4 quotient audit."""

from __future__ import annotations

import hashlib
import json
import struct
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
OUT = BASE / "theta10_whole50_full_j4_independent_audit_v2.json"
PRIME = 65521


def f(value):
    return Fraction(value[0], value[1])


def rank(rows):
    basis = {}
    for row in rows:
        work = {j: x for j, x in enumerate(row) if x}
        for pivot in sorted(basis):
            amount = work.get(pivot, 0)
            if amount:
                for j, x in basis[pivot].items():
                    value = work.get(j, 0) - amount * x
                    if value:
                        work[j] = value
                    else:
                        work.pop(j, None)
        if work:
            pivot = min(work)
            amount = work[pivot]
            basis[pivot] = {j: x / amount for j, x in work.items()}
    return len(basis)


class ColumnSpace:
    def __init__(self):
        self.pivots = {}
        self.ordered = []

    def add(self, values, tail=None):
        work = {j: x for j, x in enumerate(values) if x}
        witness = dict(tail or {})
        for pivot in self.ordered:
            amount = work.get(pivot, 0)
            if not amount:
                continue
            old, oldtail = self.pivots[pivot]
            for j, x in old.items():
                value = work.get(j, 0) - amount * x
                if value:
                    work[j] = value
                else:
                    work.pop(j, None)
            for j, x in oldtail.items():
                value = witness.get(j, 0) - amount * x
                if value:
                    witness[j] = value
                else:
                    witness.pop(j, None)
        if not work:
            return False, witness
        pivot = min(work)
        amount = work[pivot]
        self.pivots[pivot] = ({j: x / amount for j, x in work.items()}, {j: x / amount for j, x in witness.items()})
        self.ordered.append(pivot)
        self.ordered.sort()
        return True, {}


def main():
    bindings = {}

    def read(name):
        path = BASE / name
        bindings[str(path.relative_to(ROOT))] = hashlib.sha256(path.read_bytes()).hexdigest()
        result = json.loads(path.read_text())
        assert result.get("passed") is True, name
        return result

    producer = read("theta10_whole50_full_j4_gate_v3.json")
    lower_basis = read("theta10_j0123_lift_relation_basis.json")
    lower_audit = read("theta10_full_j0123_lift_kernel_independent_audit.json")
    scalar = read("theta10_j2_lift_scalar.json")
    earlier = read("theta12_necessary_j012_rank.json")
    joint = read("theta12_j0123_42term_joint_36_84p_84n_126.json")
    direct_momentum = read("theta10_k4_84n_copy0_j4_16_momentum_independent_canary.json")
    direct_d0 = read("theta12_direct_k4_84n_copy0_j4_16.json")
    assert lower_audit["passed"] and direct_momentum["value"] == [[17424, 1], [0, 1]]
    assert direct_d0["passed"]

    source_labels = [tuple(x) for x in lower_basis["source_labels"]]
    correction_labels = [tuple(x) for x in joint["source_labels"]]
    assert len(source_labels) == 650 and len(set(source_labels)) == 650
    assert len(correction_labels) == 249 and len(set(correction_labels)) == 249
    assert correction_labels == [tuple(x) for x in lower_basis["correction_labels"]]
    old_cols = {tuple(x): i for i, x in enumerate(earlier["source_labels"])}
    assert len(old_cols) == 120 and len(earlier["matrix_rows"]) == 160
    assert all(len(row) == 120 for row in earlier["matrix_rows"])
    branches = (("36", "36"), ("84", "84p"), ("84", "84n"), ("126", "126"))
    d0_j3 = {}
    d0_j4 = {}
    momentum_j4 = {}
    for k in (3, 4):
        for _, branch in branches:
            for typ in ("16", "128"):
                d0_j3[k, branch, typ] = read(f"theta12_adjoint_k{k}_{branch}_j3_{typ}.json")
    for k in (4, 5):
        for _, branch in branches:
            for typ in ("16", "128"):
                d0_j4[k, branch, typ] = read(f"theta12_adjoint_k{k}_{branch}_j4_{typ}.json")
    for _, branch in branches:
        for typ in ("16", "128"):
            momentum_j4[branch, typ] = read(f"theta10_momentum_pullback_k4_{branch}_j4_{typ}.json")

    def pair_flatten(pairs, count):
        assert len(pairs) == count
        return [f(z) for pair in pairs for z in pair]

    columns = []
    labels = []
    for k, external, branch, copy in correction_labels:
        low = [f(row[old_cols[(k, external, branch, copy)]]) for row in earlier["matrix_rows"]] if k <= 3 else [Fraction(0)] * 160
        j3 = []
        for typ, count in (("16", 48), ("128", 68)):
            j3.extend([Fraction(0)] * (2 * count) if k < 3 else pair_flatten(d0_j3[k, branch, typ]["projected_d0_values_rational_pairs"][copy], count))
        j4 = []
        for typ, count in (("16", 72), ("128", 106)):
            j4.extend([Fraction(0)] * (2 * count) if k < 4 else pair_flatten(d0_j4[k, branch, typ]["projected_d0_values_rational_pairs"][copy], count))
        column = low + j3 + j4
        assert len(column) == 748
        columns.append(column)
        labels.append((k, external, branch, copy))
    for external, branch in branches:
        expected = {"36": 34, "84p": 47, "84n": 47, "126": 55}[branch]
        for copy in range(expected):
            column = [Fraction(0)] * 392
            for typ, count in (("16", 72), ("128", 106)):
                column.extend(pair_flatten(d0_j4[5, branch, typ]["projected_d0_values_rational_pairs"][copy], count))
            assert len(column) == 748
            columns.append(column)
            labels.append((5, external, branch, copy))
    assert len(columns) == len(labels) == 432 and len(set(labels)) == 432
    assert [sum(1 for x in labels if x[0] == k) for k in range(6)] == [1, 9, 32, 78, 129, 183]

    binary = BASE / "theta12_full_j4_mod_matrix.bin"
    bindings[str(binary.relative_to(ROOT))] = hashlib.sha256(binary.read_bytes()).hexdigest()
    blob = binary.read_bytes()
    assert blob[:8] == b"J4MOD001" and struct.unpack_from("<3I", blob, 8) == (PRIME, 434, 748)
    k5_scales = {}
    for i, column in enumerate(columns):
        saved = struct.unpack_from("<748H", blob, 20 + 1496 * i)
        modular = [x.numerator * pow(x.denominator, -1, PRIME) % PRIME for x in column]
        assert all(x.denominator % PRIME for x in column)
        if i < 249:
            assert modular == list(saved)
        else:
            pivot = next(j for j, x in enumerate(saved) if x)
            scale = modular[pivot] * pow(saved[pivot], -1, PRIME) % PRIME
            assert scale and all(a == scale * b % PRIME for a, b in zip(modular, saved))
            k5_scales[i] = scale

    space = ColumnSpace()
    for column in columns:
        space.add(column)
    assert len(space.pivots) == 348

    kernel = [{int(i): f(x) for i, x in vec} for vec in lower_basis["p0_kernel_vectors"]]
    assert len(kernel) == 53 and len(lower_basis["fifty_joint_relations"]) == 50
    j2 = [[f(x) for x in scalar["scalar_j2_responses_on_50_relation_basis"][r]] for r in (0, 2)]
    assert all(len(row) == 50 for row in j2)
    residuals = []
    for t, vector in enumerate(lower_basis["fifty_joint_relations"]):
        coeff = {int(i): f(x) for i, x in vector}
        correction = {i: x for i, x in coeff.items() if i < 249}
        leading = {}
        for i, x in coeff.items():
            if i < 249:
                continue
            for j, y in kernel[i - 249].items():
                leading[j] = leading.get(j, 0) + x * y
        residual = [Fraction(0)] * 748
        for col, weight in correction.items():
            for row in range(392, 748):
                residual[row] += weight * columns[col][row]
        for index, weight in leading.items():
            if not weight:
                continue
            k, _, branch, copy = source_labels[index]
            if k != 4:
                continue
            for typ, count, offset in (("16", 72, 392), ("128", 106, 536)):
                values = pair_flatten(momentum_j4[branch, typ]["projected_momentum_values_rational_pairs"][copy], count)
                for j, x in enumerate(values):
                    residual[offset + j] += weight * x
        assert all(x == 0 for x in residual[:392])
        residuals.append(residual)
    assert len(residuals) == 50
    new_rank = 0
    dependencies = []
    for t, column in enumerate(residuals):
        independent, tail = space.add(column, {t: Fraction(1)})
        if independent:
            new_rank += 1
        else:
            dependencies.append(tail)
    assert new_rank == 4 and len(dependencies) == 46
    assert rank([[tail.get(i, 0) for i in range(50)] for tail in dependencies]) == 46
    assert all(sum(weight * j2[r][i] for i, weight in tail.items()) == 0 for tail in dependencies for r in range(2))
    assert rank(j2) == 2
    assert producer["correction_rank"] == 348
    assert producer["new_j4_obstruction_rank"] == 4
    assert producer["j4_necessary_liftable_dimension"] == 46
    assert producer["scalar_j2_rank_on_j4_necessary_kernel"] == 0

    # Portable target-side certificates: exact rational 117-row duals are
    # checked against every source column, not just a selected/modular image.
    target_duals = []
    for item in producer["scalar_target_duals"]:
        dual = {int(i): f(value) for i, value in item["rows"]}
        assert len(dual) == len(item["rows"]) == 117
        assert max(dual) < 748
        target_duals.append(dual)
    assert len(target_duals) == 2
    for dual in target_duals:
        for column in columns:
            assert sum(weight * column[row] for row, weight in dual.items()) == 0
    target_responses = [
        [sum(weight * residual[row] for row, weight in dual.items()) for residual in residuals]
        for dual in target_duals
    ]
    assert target_responses == j2
    assert rank(target_responses) == 2
    assert producer["obstruction_pivot_relation_indices"] == [3, 4, 5, 6]
    for i, dual in enumerate(target_duals):
        assert dual[2]
        # A unit mutation of a correction-column row 2 would be detected.
        assert sum(weight * columns[0][row] for row, weight in dual.items()) + dual[2] == dual[2]

    report = {
        "schema": "theta10_whole50_full_j4_independent_audit_v2",
        "passed": True,
        "scope": "Independent exact sector-receipt reassembly of all432 correction columns on all748 invariant real target rows, complete frozen50 leading/correction residuals, and rational 46D relation space. Both portable 117-row target duals annihilate every correction column and pull back exactly to the two j2 scalar rows on all50 relations. Source sector receipts are hash-bound, with independent original-transport k4/84n momentum and D0 canaries; a full k5 direct transport replay is not included. This is a necessary j0..4 first-lift obstruction, not a full higher-grade or physical quotient theorem.",
        "source_correction_columns": 432,
        "target_real_rows": 748,
        "correction_rank": 348,
        "fifty_lower_relations": 50,
        "new_j4_obstruction_rank": 4,
        "j4_necessary_kernel_dimension": 46,
        "scalar_j2_rank_on_necessary_kernel": 0,
        "portable_target_dual_supports": [len(dual) for dual in target_duals],
        "portable_duals_annihilate_all_432_correction_columns": True,
        "portable_dual_pullbacks_equal_both_j2_scalar_rows_on_all_50": True,
        "one_unit_column_mutation_detected_by_each_dual": True,
        "modular_k5_scaling_count": len(k5_scales),
        "input_sha256": bindings,
    }
    assert not OUT.exists(), OUT
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(hashlib.sha256(OUT.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
