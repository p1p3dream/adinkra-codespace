#!/usr/bin/env python3
"""Independent one-prime full j0..4 theta12 matrix and dual replay."""

import hashlib
import json
import struct
from fractions import Fraction
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PRIMARY = BASE / "theta12_full_j4_mod_gate.json"
DUAL = BASE / "theta12_full_j4_mod_dual.json"
MATRIX = BASE / "theta12_full_j4_mod_matrix.bin"
OLD = BASE / "theta12_necessary_j012_rank.json"
JOINT = BASE / "theta12_j0123_42term_joint_36_84p_84n_126.json"
DEFECT = BASE / "theta12_j4_two_j2_witnesses.json"
OUT = BASE / "theta12_full_j4_mod_independent_audit_v1.json"
P = 65521


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def mod(pair):
    value = Fraction(pair[0], pair[1])
    assert value.denominator % P
    return value.numerator * pow(value.denominator, -1, P) % P


def rank(columns):
    basis = {}
    for column in columns:
        work = np.array(column, dtype=np.int64) % P
        for pivot in sorted(basis):
            prior = basis[pivot]
            if work[pivot]:
                work = (work - work[pivot] * prior) % P
        nonzero = np.flatnonzero(work)
        if len(nonzero):
            pivot = int(nonzero[0])
            basis[pivot] = (work * pow(int(work[pivot]), -1, P)) % P
    return len(basis)


def main():
    primary, dual, old, joint, defect = [json.loads(path.read_text()) for path in
                                         (PRIMARY, DUAL, OLD, JOINT, DEFECT)]
    assert all(x["passed"] for x in (primary, dual, old, joint, defect))
    assert primary["prime"] == dual["prime"] == P
    for name, digest in primary["bindings"].items():
        assert sha(ROOT / name) == digest
    assert sha(MATRIX) == dual["matrix_sha256"]
    blob = MATRIX.read_bytes()
    assert blob[:8] == b"J4MOD001"
    prime, count, rows = struct.unpack_from("<3I", blob, 8)
    assert (prime, count, rows) == (P, 434, 748)
    assert len(blob) == 20 + 2 * count * rows
    raw = np.frombuffer(blob, dtype="<u2", offset=20).reshape(count, rows)
    assert raw.max() < P
    assert len(joint["source_labels"]) == 249
    old_index = {tuple(label): i for i, label in enumerate(old["source_labels"])}
    j3 = {}
    j4 = {}
    paths = [PRIMARY, DUAL, MATRIX, OLD, JOINT, DEFECT]
    for k in (3, 4):
        for branch in ("36", "84p", "84n", "126"):
            for typ in ("16", "128"):
                path = BASE / f"theta12_adjoint_k{k}_{branch}_j3_{typ}.json"
                j3[k, branch, typ] = json.loads(path.read_text())
                paths.append(path)
    for branch in ("36", "84p", "84n", "126"):
        for typ in ("16", "128"):
            path = BASE / f"theta12_adjoint_k4_{branch}_j4_{typ}.json"
            j4[branch, typ] = json.loads(path.read_text())
            paths.append(path)
    # Reassemble every k0..4 column from the original rational sector receipts.
    for col, label in enumerate(joint["source_labels"]):
        k, typ, branch, copy = label
        expected = ([mod(row[old_index[tuple(label)]]) for row in old["matrix_rows"]]
                    if k <= 3 else [0] * 160)
        for target, count_target in (("16", 48), ("128", 68)):
            expected.extend([mod(component) for pair in
                j3[k, branch, target]["projected_d0_values_rational_pairs"][copy]
                for component in pair] if k >= 3 else [0] * (2 * count_target))
        assert len(expected) == 392
        for target, count_target in (("16", 72), ("128", 106)):
            expected.extend([mod(component) for pair in
                j4[branch, target]["projected_d0_values_rational_pairs"][copy]
                for component in pair] if k == 4 else [0] * (2 * count_target))
        assert len(expected) == 748 and np.array_equal(raw[col], expected)
    # Check every k5 column and all sector counts, with no exact-rank claim for k5.
    offset = 249
    prefixes = []
    for branch, copies in (("36", 34), ("84p", 47), ("84n", 47), ("126", 55)):
        path = BASE / f"theta12_k5_{branch}_mod_j4_image_v2.json"
        data = json.loads(path.read_text())
        assert data["passed"] and data["prime"] == P
        assert data["source_modular_nullity"] == copies
        assert len(data["image_columns_mod"]) == copies
        for values in data["image_columns_mod"]:
            assert len(values) == 356
            assert not any(raw[offset, :392])
            assert np.array_equal(raw[offset, 392:], values)
            offset += 1
        prefixes.append((branch, offset))
        paths.append(path)
    assert offset == 432
    for which in range(2):
        expected = [0] * 392
        for typ in ("16", "128"):
            expected.extend(mod(component) for pair in
                defect["sectors"][typ]["outputs"][which] for component in pair)
        assert np.array_equal(raw[432 + which], expected)
    ranks = [rank(raw[:n]) for n in (249, 283, 330, 377, 432, 433, 434)]
    assert ranks == [245, 279, 297, 331, 348, 349, 350]
    assert [x["full_rank"] for x in primary["prefix"]] == ranks[:5]
    assert primary["full_rank"] == ranks[4]
    assert primary["plus_first_defect_rank"] == ranks[5]
    assert primary["plus_both_defects_rank"] == ranks[6]
    responses = []
    for witness in dual["witnesses"]:
        vec = np.zeros(748, dtype=np.int64)
        for row, value in witness["support"]:
            vec[row] = value
        dots = np.asarray(raw.astype(np.int64) @ vec, dtype=np.int64) % P
        assert np.count_nonzero(dots[:432]) == 0
        assert list(map(int, dots[432:])) == witness["defect_responses"]
        responses.append([int(x) for x in dots[432:]])
    det = (responses[0][0] * responses[1][1] -
           responses[0][1] * responses[1][0]) % P
    assert det == dual["response_determinant_mod"] and det != 0
    out = {
        "schema": "theta12-full-j4-mod-independent-audit-v1",
        "passed": True,
        "bindings": {str(path.relative_to(ROOT)): sha(path) for path in paths},
        "matrix_shape": [748, 432],
        "all_249_k0_to_k4_columns_reassembled": True,
        "all_183_k5_columns_matched": True,
        "all_748_target_rows_replayed": True,
        "prefix_ranks_mod_65521": ranks,
        "dual_witnesses": len(responses),
        "dual_defect_determinant_mod_65521": det,
        "scope": "One-prime modular j0..4 necessary screening only. K5 source bases remain modular, and characteristic-zero rank, physical completeness, other target grades and first lift remain open.",
    }
    assert not OUT.exists()
    OUT.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
