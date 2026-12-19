#!/usr/bin/env python3
"""One-prime joint j0..4 gate for two displayed theta-ten symbols."""

from fractions import Fraction
from hashlib import sha256
import json
import struct
from pathlib import Path

from direct_splitting_fourform330_d1_320_theta12_k5_mod_j4_preflight import rank

DIR = Path("results/direct_splitting_fourform330_d1_20261031")
P = 65521
BRANCHES = (("36", "36"), ("84", "84p"), ("84", "84n"), ("126", "126"))


def sha(path):
    return sha256(path.read_bytes()).hexdigest()


def mod(pair):
    value = Fraction(*pair)
    assert value.denominator % P
    return value.numerator * pow(value.denominator, -1, P) % P


def main():
    paths = []
    def read(name):
        path = DIR / name
        paths.append(path)
        return json.loads(path.read_text())

    low = read("theta12_necessary_j012_rank.json")
    full = read("theta12_j0123_42term_joint_36_84p_84n_126.json")
    labels = [tuple(x) for x in full["source_labels"]]
    old_index = {tuple(x): i for i, x in enumerate(low["source_labels"])}
    assert len(labels) == 249
    sector = {}
    for k in (3, 4):
        for typ, branch in BRANCHES:
            for target in ("16", "128"):
                sector[k, branch, 3, target] = read(f"theta12_adjoint_k{k}_{branch}_j3_{target}.json")
    for typ, branch in BRANCHES:
        for target in ("16", "128"):
            sector[4, branch, 4, target] = read(f"theta12_adjoint_k4_{branch}_j4_{target}.json")
    columns = []
    for label in labels:
        k, typ, branch, copy = label
        if k <= 3:
            source = old_index[label]
            vector = [mod(row[source]) for row in low["matrix_rows"]]
        else:
            vector = [0] * 160
        for target, count in (("16", 48), ("128", 68)):
            if k < 3:
                vector += [0] * (2 * count)
            else:
                values = sector[k, branch, 3, target]["projected_d0_values_rational_pairs"][copy]
                assert len(values) == count
                vector += [mod(component) for pair in values for component in pair]
        assert len(vector) == 392
        if k < 4:
            vector += [0] * 356
        else:
            for target, count in (("16", 72), ("128", 106)):
                values = sector[4, branch, 4, target]["projected_d0_values_rational_pairs"][copy]
                assert len(values) == count
                vector += [mod(component) for pair in values for component in pair]
        assert len(vector) == 748
        columns.append(vector)
    lower_rank = rank([v[:392] for v in columns], P)
    assert lower_rank == 185
    low_plus_j4_rank = rank(columns, P)
    prefix = [{"through": "k0..4", "columns": len(columns),
               "full_rank": low_plus_j4_rank}]
    for branch in ("36", "84p", "84n", "126"):
        data = read(f"theta12_k5_{branch}_mod_j4_image_v2.json")
        assert data["passed"] and data["prime"] == P
        columns += [[0] * 392 + values for values in data["image_columns_mod"]]
        prefix.append({"through": branch, "columns": len(columns),
                       "full_rank": rank(columns, P)})
    defects = read("theta12_j4_two_j2_witnesses.json")
    rhs = []
    for witness in range(2):
        vector = [0] * 392
        for target in ("16", "128"):
            vector += [mod(component) for pair in defects["sectors"][target]["outputs"][witness]
                       for component in pair]
        assert len(vector) == 748
        rhs.append(vector)
    base = rank(columns, P)
    with_one = rank(columns + rhs[:1], P)
    with_two = rank(columns + rhs, P)
    matrix_path = DIR / "theta12_full_j4_mod_matrix.bin"
    with matrix_path.open("wb") as stream:
        stream.write(b"J4MOD001")
        stream.write(struct.pack("<3I", P, len(columns) + len(rhs), 748))
        for vector in columns + rhs:
            stream.write(struct.pack("<748H", *vector))
    result = {"schema": "theta12_full_j4_mod_gate_v1", "passed": True,
              "prime": P, "source_columns": len(columns), "target_real_rows": 748,
              "lower_j0123_rank": lower_rank, "prefix": prefix,
              "full_rank": base, "plus_first_defect_rank": with_one,
              "plus_both_defects_rank": with_two,
              "bindings": {str(path): sha(path) for path in paths},
              "boundary": "One-prime necessary j0..4 triage only. Characteristic-zero membership, full theta-eleven target, physical source ABI, and first lift remain open."}
    out = DIR / "theta12_full_j4_mod_gate.json"
    out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(out, sha(out), lower_rank, prefix, base, with_one, with_two)


if __name__ == "__main__":
    main()
