#!/usr/bin/env python3
"""Independent one-prime reassembly of the full j0..5 necessary matrix."""

import hashlib
import json
import struct
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PRODUCER = BASE / "theta12_full_j5_mod_gate_v3.json"
MATRIX = BASE / "theta12_full_j4_mod_matrix.bin"
OUT = BASE / "theta12_full_j5_mod_gate_independent_v1.json"
P = 65521
BRANCHES = (("36", 34, 34, 24), ("84p", 47, 51, 34),
            ("84n", 47, 51, 34), ("126", 55, 65, 38))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rational(value):
    numerator, denominator = value
    assert denominator % P
    return numerator * pow(denominator, -1, P) % P


def flatten(values):
    return [rational(component) for pair in values for component in pair]


def rank_extend(columns, prior=None):
    basis = {} if prior is None else dict(prior)
    pivots = []
    for colno, column in enumerate(columns):
        vector = np.asarray(column, dtype=np.int64).copy()
        for pivot in sorted(basis):
            coefficient = int(vector[pivot])
            if coefficient:
                vector[pivot:] = (vector[pivot:] - coefficient * basis[pivot][pivot:]) % P
        support = np.flatnonzero(vector)
        if support.size:
            pivot = int(support[0])
            vector[pivot:] = vector[pivot:] * pow(int(vector[pivot]), -1, P) % P
            basis[pivot] = vector
            pivots.append(colno)
    return basis, pivots


def main():
    assert not OUT.exists()
    producer = json.loads(PRODUCER.read_text())
    assert producer["passed"] and producer["prime"] == P
    for name, digest in producer["bindings"].items():
        assert sha(BASE / name) == digest, name
    cache = {}
    def get(name):
        if name not in cache:
            data = json.loads((BASE / name).read_text())
            assert data["passed"]
            cache[name] = data
        return cache[name]
    relations = get("theta10_j0123_lift_relation_basis.json")
    lower = get("theta12_j0123_42term_joint_36_84p_84n_126.json")
    labels = [tuple(label) for label in relations["source_labels"]]
    correction_labels = [tuple(label) for label in relations["correction_labels"]]
    assert len(labels) == 650 and len(correction_labels) == 249
    assert correction_labels == [tuple(label) for label in lower["source_labels"]]
    assert len(relations["fifty_joint_relations"]) == 50
    assert Counter(label[0] for label in labels) == Counter({0: 3, 1: 15, 2: 46, 3: 78, 4: 118, 5: 130, 6: 118, 7: 78, 8: 46, 9: 15, 10: 3})
    raw = MATRIX.read_bytes()
    assert raw[:8] == b"J4MOD001"
    assert struct.unpack_from("<3I", raw, 8) == (P, 434, 748)
    assert len(raw) == 20 + 434 * 748 * 2
    archive = [np.frombuffer(raw, dtype="<u2", count=748, offset=20 + col * 1496).astype(np.int64)
               for col in range(432)]
    assert all(len(col) == 748 for col in archive)
    low = get("theta12_necessary_j012_rank.json")
    low_index = {tuple(label): i for i, label in enumerate(low["source_labels"])}
    assert len(low_index) == 120 and len(low["matrix_rows"]) == 160
    correction = []
    for label in correction_labels:
        k, typ, branch, copy = label
        if k <= 3:
            column = [rational(row[low_index[label]]) for row in low["matrix_rows"]]
        else:
            column = [0] * 160
        for target, count in (("16", 48), ("128", 68)):
            if k < 3:
                column.extend([0] * (2 * count))
            else:
                values = get(f"theta12_adjoint_k{k}_{branch}_j3_{target}.json")
                column.extend(flatten(values["projected_d0_values_rational_pairs"][copy]))
        assert len(column) == 392
        if k == 4:
            for target in ("16", "128"):
                values = get(f"theta12_adjoint_k4_{branch}_j4_{target}.json")
                column.extend(flatten(values["projected_d0_values_rational_pairs"][copy]))
        else:
            column.extend([0] * 356)
        assert len(column) == 748
        correction.append(np.array(column, dtype=np.int64))
    assert all(np.array_equal(correction[i], archive[i]) for i in range(249))
    def sector(prefix, branch, target):
        return get(f"{prefix}_{branch}_j{5 if 'j5' in prefix else 4}_{target}.json")
    def pair_block(prefix, branch, target, copy, key):
        data = get(f"{prefix}_{branch}_{target}.json")
        return flatten(data[key][copy])
    j5_d0 = {}
    j5_momentum = {}
    for branch, k5_count, k6_count, source_count in BRANCHES:
        for target, complex_rows in (("16", 96), ("128", 130)):
            for k, count in ((5, k5_count), (6, k6_count)):
                name = f"theta12_adjoint_k{k}_{branch}_j5_{target}.json"
                values = get(name)["projected_d0_values_rational_pairs"]
                assert len(values) == count and all(len(row) == complex_rows for row in values)
                j5_d0[k, branch, target] = values
            name = f"theta10_momentum_pullback_k5_{branch}_j5_{target}.json"
            values = get(name)["projected_momentum_values_rational_pairs"]
            assert len(values) == source_count and all(len(row) == complex_rows for row in values)
            j5_momentum[branch, target] = values
    def j5_d0_column(k, branch, copy):
        return np.array(flatten(j5_d0[k, branch, "16"][copy]) +
                        flatten(j5_d0[k, branch, "128"][copy]), dtype=np.int64)
    cursor = 249
    for branch, k5_count, _, _ in BRANCHES:
        for copy in range(k5_count):
            j4 = []
            for target in ("16", "128"):
                name = f"theta12_adjoint_k5_{branch}_j4_{target}.json"
                j4.extend(flatten(get(name)["projected_d0_values_rational_pairs"][copy]))
            exact_j4 = np.array([0] * 392 + j4, dtype=np.int64)
            saved_j4 = archive[cursor + copy]
            support = np.flatnonzero(saved_j4)
            assert support.size and exact_j4[support[0]]
            scale = int(exact_j4[support[0]]) * pow(int(saved_j4[support[0]]), -1, P) % P
            assert scale and np.array_equal(exact_j4 % P, saved_j4 * scale % P)
            correction.append(np.concatenate((exact_j4, j5_d0_column(5, branch, copy))))
        cursor += k5_count
    assert cursor == 432
    for index in range(249):
        correction[index] = np.concatenate((correction[index], np.zeros(452, dtype=np.int64)))
    for branch, _, k6_count, _ in BRANCHES:
        for copy in range(k6_count):
            correction.append(np.concatenate((np.zeros(748, dtype=np.int64),
                                              j5_d0_column(6, branch, copy))))
    assert len(correction) == 633 and all(len(col) == 1200 for col in correction)
    # Momentum preserves radical degree: only k4 contributes j4 and k5 j5.
    j4_momentum = {(branch, target): get(f"theta10_momentum_pullback_k4_{branch}_j4_{target}.json")
                   ["projected_momentum_values_rational_pairs"]
                   for branch, _, _, _ in BRANCHES for target in ("16", "128")}
    j4_d0 = {(branch, target): get(f"theta12_adjoint_k4_{branch}_j4_{target}.json")
             ["projected_d0_values_rational_pairs"]
             for branch, _, _, _ in BRANCHES for target in ("16", "128")}
    scalar = {(k, branch): get(f"theta10_scalar_all_j3_k{k}_{branch}.json")
              ["scalar_coordinate_values_rational_pairs"]
              for k in (3, 4, 5) for branch, _, _, _ in BRANCHES}
    residual = []
    scalar_rows = []
    for relation in relations["fifty_joint_relations"]:
        out = np.zeros(1200, dtype=np.int64)
        s = np.zeros(4, dtype=np.int64)
        for index, weight_pair in relation:
            weight = rational(weight_pair)
            if index < 249:
                k, typ, branch, copy = correction_labels[index]
                if k == 4:
                    for target, offset in (("16", 392), ("128", 536)):
                        terms = flatten(j4_d0[branch, target][copy])
                        out[offset:offset + len(terms)] += weight * np.array(terms)
                continue
            for source_index, kernel_weight in relations["p0_kernel_vectors"][index - 249]:
                source_weight = weight * rational(kernel_weight) % P
                k, typ, branch, copy = labels[source_index]
                if k == 4:
                    for target, offset in (("16", 392), ("128", 536)):
                        terms = flatten(j4_momentum[branch, target][copy])
                        out[offset:offset + len(terms)] += source_weight * np.array(terms)
                if k == 5:
                    for target, offset in (("16", 748), ("128", 940)):
                        terms = flatten(j5_momentum[branch, target][copy])
                        out[offset:offset + len(terms)] += source_weight * np.array(terms)
                if k in (3, 4, 5):
                    s += source_weight * np.array(flatten(scalar[k, branch][copy]))
        residual.append(out % P)
        scalar_rows.append(s % P)
    assert len(residual) == len(scalar_rows) == 50
    basis, _ = rank_extend(correction)
    correction_rank = len(basis)
    plain, _ = rank_extend(residual, basis)
    augmented_basis = {pivot: np.concatenate((vector, np.zeros(4, dtype=np.int64)))
                       for pivot, vector in basis.items()}
    augmented = [np.concatenate((vector, scalar_part))
                 for vector, scalar_part in zip(residual, scalar_rows)]
    with_scalar, _ = rank_extend(augmented, augmented_basis)
    assert (correction_rank, len(plain), len(with_scalar)) == (551, 559, 559)
    assert [correction_rank, len(plain), len(with_scalar)] == [
        producer["correction_rank_mod_prime"],
        producer["correction_plus_source_rank_mod_prime"],
        producer["correction_plus_source_plus_scalar_rank_mod_prime"]]
    report = {"schema": "direct-theta12-full-j5-mod-gate-independent-v1",
              "passed": True, "prime": P,
              "correction_columns": 633, "source_relations": 50,
              "target_real_rows": 1200, "j3_scalar_real_rows": 4,
              "modular_ranks": [correction_rank, len(plain), len(with_scalar)],
              "modular_necessary_kernel_dimension": 50 - (len(plain) - correction_rank),
              "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                               for path in (PRODUCER, MATRIX)},
              "sector_receipt_sha256": producer["bindings"],
              "scope": "Independent exact source-label and sector-column assembly plus one-prime modular rank replay of the full j0..5 necessary target matrix. Exact k5 j4 and j5 column parts share one normalization; the old mixed-normalization binary is used only as a proportionality canary. Momentum preserves radical degree, so only k4/k5 leading sources enter j4/j5. Rank551→559→559 at p65521 is modular triage only, not a characteristic-zero first-lift theorem."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
