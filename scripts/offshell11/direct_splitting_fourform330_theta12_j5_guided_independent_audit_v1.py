#!/usr/bin/env python3
"""Independent exact 17-mask j5 correction/dual replay."""

import hashlib
import json
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
OUT = BASE / "theta12_j5_guided_exact_independent_audit_v1.json"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def q(x):
    return Q(x[0], x[1])


def sparse_rank(columns):
    pivots = {}
    for column in columns:
        work = {i: v for i, v in enumerate(column) if v}
        while work:
            i = min(work)
            if i not in pivots:
                pivot = work[i]
                pivots[i] = {j: value / pivot for j, value in work.items()}
                break
            factor = work[i]
            for j, value in pivots[i].items():
                new = work.get(j, Q(0)) - factor * value
                if new:
                    work[j] = new
                else:
                    work.pop(j, None)
    return len(pivots)


def main():
    files = {}

    def get(name):
        if name not in files:
            path = BASE / name
            files[name] = (json.loads(path.read_text()), sha(path))
        return files[name][0]

    p = get("theta12_j5_guided_exact_v1.json")
    old = get("theta12_necessary_j012_rank.json")
    low = get("theta12_j0123_42term_joint_36_84p_84n_126.json")
    relations = get("theta10_j0123_lift_relation_basis.json")
    guided = get("theta12_j5_guided_p3_v1.json")
    assert all(x["passed"] for x in (p, old, low, relations, guided))
    masks = guided["target_masks"]
    assert len(masks) == 17 and len(set(x["physical_mask"] for x in masks)) == 17
    for item in masks:
        assert item["physical_mask"].bit_count() == 11
        assert (item["physical_mask"] & 65535).bit_count() == 5
    assert guided["k6_all_source_weight_annihilation"]
    assert {b: guided["structural_projected_action"][b]["k6_radical_action_nonzero"]
            for b in ("36", "84p", "84n", "126")} == dict.fromkeys(("36", "84p", "84n", "126"), 0)
    assert [guided["structural_projected_action"][b]["k5_active_action_nonzero"]
            for b in ("36", "84p", "84n", "126")] == [0, 0, 26, 0]
    labels = [tuple(x) for x in low["source_labels"]]
    assert len(labels) == 249 and len(set(labels)) == 249
    oldindex = {tuple(label): i for i, label in enumerate(old["source_labels"])}
    assert len(oldindex) == 120
    source_labels = [tuple(x) for x in relations["source_labels"]]
    assert len(source_labels) == 650
    j3 = {}
    j4 = {}
    momentum = {}
    for k in (3, 4):
        for branch in ("36", "84p", "84n", "126"):
            for typ in ("16", "128"):
                j3[k, branch, typ] = get(f"theta12_adjoint_k{k}_{branch}_j3_{typ}.json")
    for k in (4, 5):
        for branch in ("36", "84p", "84n", "126"):
            for typ in ("16", "128"):
                j4[k, branch, typ] = get(f"theta12_adjoint_k{k}_{branch}_j4_{typ}.json")
                if k == 4:
                    momentum[branch, typ] = get(f"theta10_momentum_pullback_k4_{branch}_j4_{typ}.json")
    columns = []
    for label in labels:
        k, ext, branch, copy = label
        col = ([q(row[oldindex[label]]) for row in old["matrix_rows"]]
               if k <= 3 else [Q(0)] * 160)
        for typ, size in (("16", 48), ("128", 68)):
            if k < 3:
                col.extend([Q(0)] * (2 * size))
            else:
                values = j3[k, branch, typ]["projected_d0_values_rational_pairs"][copy]
                assert len(values) == size
                col.extend(q(z) for pair in values for z in pair)
        assert len(col) == 392
        if k == 4:
            for typ, size in (("16", 72), ("128", 106)):
                values = j4[k, branch, typ]["projected_d0_values_rational_pairs"][copy]
                assert len(values) == size
                col.extend(q(z) for pair in values for z in pair)
        else:
            col.extend([Q(0)] * 356)
        col.extend([Q(0)] * 34)
        assert len(col) == 782
        columns.append(col)
    for branch, count in (("36", 34), ("84p", 47), ("84n", 47), ("126", 55)):
        for copy in range(count):
            col = [Q(0)] * 392
            for typ, size in (("16", 72), ("128", 106)):
                values = j4[5, branch, typ]["projected_d0_values_rational_pairs"][copy]
                assert len(values) == size
                col.extend(q(z) for pair in values for z in pair)
            if branch == "84n":
                values = guided["k5_correction_84n_rational_pairs"][copy]
                assert len(values) == 17
                col.extend(q(z) for pair in values for z in pair)
            else:
                col.extend([Q(0)] * 34)
            assert len(col) == 782
            columns.append(col)
    assert len(columns) == 432
    assert sparse_rank([col[:748] for col in columns]) == p["lower_correction_rank"] == 348
    assert sparse_rank(columns) == p["correction_rank"] == 356
    defects = []
    for w, relation_index in enumerate((10, 11)):
        relation = {int(i): q(z) for i, z in relations["fifty_joint_relations"][relation_index]}
        leading = defaultdict(Q)
        for i, value in relation.items():
            if i < 249:
                continue
            for idx, z in relations["p0_kernel_vectors"][i - 249]:
                leading[idx] += value * q(z)
        defect = [Q(0)] * 782
        for i, value in leading.items():
            k, ext, branch, copy = source_labels[i]
            if k != 4 or not value:
                continue
            offset = 392
            for typ, size in (("16", 72), ("128", 106)):
                vals = momentum[branch, typ]["projected_momentum_values_rational_pairs"][copy]
                assert len(vals) == size
                for row, pair in enumerate(vals):
                    defect[offset + 2 * row] += value * q(pair[0])
                    defect[offset + 2 * row + 1] += value * q(pair[1])
                offset += 2 * size
        for i, value in relation.items():
            if i < 249 and value:
                for row in range(392, 748):
                    defect[row] += value * columns[i][row]
        guided_values = guided["leading_momentum_rational_pairs"][w]
        for row, pair in enumerate(guided_values):
            defect[748 + 2 * row] = q(pair[0])
            defect[748 + 2 * row + 1] = q(pair[1])
        defects.append(defect)
    assert sparse_rank(columns + defects) == p["augmented_with_two_j3_leading_rank"] == 358
    duals = []
    for item in p["two_target_duals"]:
        dual = {int(i): q(z) for i, z in item["rows"]}
        assert len(dual) in (184, 185)
        assert all(sum(value * col[i] for i, value in dual.items()) == 0 for col in columns)
        pair = [sum(value * defect[i] for i, value in dual.items()) for defect in defects]
        assert pair == [q(z) for z in item["pairings"]]
        duals.append(pair)
    det = duals[0][0] * duals[1][1] - duals[0][1] * duals[1][0]
    assert [det.numerator, det.denominator] == p["dual_response_determinant"]
    assert det
    for filename, digest in p["bindings"].items():
        assert files[filename][1] == digest if filename in files else sha(BASE / filename) == digest
    report = {
        "schema": "theta12-j5-guided-exact-independent-audit-v1", "passed": True,
        "target_rows": 782, "source_columns": 432,
        "lower_correction_rank": 348, "full_correction_rank": 356,
        "two_witness_augmented_rank": 358,
        "dual_supports": [len(item["rows"]) for item in p["two_target_duals"]],
        "dual_response_determinant": [det.numerator, det.denominator],
        "physical_j5_masks": 17, "k6_preadjoint_zero": True,
        "bindings": {str((BASE / n).relative_to(ROOT)): digest for n, (_, digest) in files.items()},
        "scope": "Independent exact 782x432 correction-column assembly from sector receipts, rank356, two displayed j3-scalar witness defects raising rank to358, and two rational target duals annihilating every correction column with nonzero response determinant. Seventeen physical j5 masks and producer preadjoint k6 zero are structurally bound, but full original-transport action of every selected mask is not independently replayed. This excludes only the two displayed witnesses under k0..6 corrections, not arbitrary scalar combinations or full first lift.",
    }
    assert not OUT.exists()
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
