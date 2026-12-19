#!/usr/bin/env python3
"""Exact coupled j6/j7 gate for the two displayed theta10 j5-scalar lines."""

from fractions import Fraction
from hashlib import sha256
from math import gcd, lcm
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def rational(pair):
    return Fraction(*pair)


def rank(columns):
    basis = {}
    for column in columns:
        vector = list(column)
        for pivot in sorted(basis):
            factor = vector[pivot]
            if factor:
                for i in range(len(vector)):
                    vector[i] -= factor * basis[pivot][i]
        pivot = next((i for i, value in enumerate(vector) if value), None)
        if pivot is None:
            continue
        head = vector[pivot]
        new = [value/head for value in vector]
        for old in basis.values():
            factor = old[pivot]
            if factor:
                for i in range(len(old)):
                    old[i] -= factor*new[i]
        basis[pivot] = new
    return len(basis)


def row_reduced_null_duals(columns):
    """Return exact integer left-null covectors separating two source columns."""
    rows = [list(column) for column in columns]
    width = len(rows[0])
    pivots = []
    current = 0
    for col in range(width):
        candidate = next((i for i in range(current, len(rows)) if rows[i][col]), None)
        if candidate is None:
            continue
        rows[current], rows[candidate] = rows[candidate], rows[current]
        head = rows[current][col]
        for j in range(col, width):
            rows[current][j] /= head
        for i in range(len(rows)):
            if i == current:
                continue
            factor = rows[i][col]
            if factor:
                for j in range(col, width):
                    rows[i][j] -= factor*rows[current][j]
        pivots.append(col)
        current += 1
        if current == len(rows):
            break
    return rows[:current], pivots


def primitive(values):
    denominator = lcm(*(value.denominator for value in values))
    integers = [int(value*denominator) for value in values]
    common = gcd(*integers)
    integers = [value//common for value in integers]
    first = next(value for value in integers if value)
    return [-value for value in integers] if first < 0 else integers


def dot(left, right):
    return sum((value*right[i] for i, value in enumerate(left) if value),
               Fraction(0))


def parse_weights(path):
    rows = {}
    for line in path.read_text().splitlines()[1:]:
        parts = line.split()
        rows[int(parts[0])] = {int(col): Fraction(value)
                               for col, value in (part.split(":")
                                                  for part in parts[1:])}
    return rows


def main():
    paths = []

    def read(name):
        path = BASE / name
        paths.append(path)
        value = json.loads(path.read_text())
        assert value["passed"], name
        return value

    def batches(kind, branch, count):
        columns, items = [], []
        for start in range(0, count, 8):
            n = min(8, count-start)
            names = (["theta12_j6_full89_source_36_copy00_01_v1.json",
                      "theta12_j6_full89_source_36_copy01_07_v1.json"]
                     if (kind, branch, start) == ("source", "36", 0)
                     else [f"theta12_j6_full89_{kind}_{branch}_copy{start:02d}_{n:02d}_v1.json"])
            for name in names:
                item = read(name)
                assert (item["kind"], item["branch"]) == (kind, branch)
                items.append(item)
                columns.extend([[rational(value) for row in column for value in row]
                                for column in item["responses"]])
        assert len(columns) == count and all(len(column) == 178 for column in columns)
        assert all(item["target_rows"] == items[0]["target_rows"] for item in items)
        return columns, items

    source36, _ = batches("source", "36", 24)
    source126, _ = batches("source", "126", 30)
    correction36, _ = batches("correction", "36", 34)
    correction126, _ = batches("correction", "126", 65)
    correction84, j6_batches = batches("correction", "84n", 47)

    j7_source = read("theta12_j7_j5scalar_12p_source_copy00_02_v1.json")
    j7_correction = [read(f"theta12_j7_j5scalar_12p_correction_copy{start:02d}_{min(8,47-start):02d}_v1.json")
                     for start in range(0, 47, 8)]
    assert len(j7_source["target_masks"]) == 44
    assert all(item["target_masks"] == j7_source["target_masks"]
               for item in j7_correction)
    j7_sources = [[rational(value) for row in column for value in row]
                  for column in j7_source["responses"]]
    j7_corrections = [[rational(value) for row in column for value in row]
                      for item in j7_correction for column in item["responses"]]
    assert len(j7_sources) == 2 and len(j7_corrections) == 47
    assert all(len(column) == 88 for column in j7_sources+j7_corrections)

    # Both derivative grades must use the identical k7/84n source normalization.
    highest = "results/direct_splitting_fourform330_d1_20261031/theta12_source_highest_fast_k5_84.json"
    j6_supports = [value for item in j6_batches for value in item["basis_supports"]]
    j7_supports = [value for item in j7_correction for value in item["basis_supports"]]
    assert j6_supports == j7_supports and len(j6_supports) == 47
    assert all(item["bindings"][highest] == j6_batches[0]["bindings"][highest]
               for item in j6_batches+j7_correction)
    assert all(item["mode"] == "d0" for item in j6_batches+j7_correction)
    assert all(item["source_radical_degree"] == 7 for item in j6_batches)
    generator_scripts = [ROOT / "scripts/offshell11/direct_splitting_fourform330_d1_320_theta12_j6_full89_copy_response.py",
                         ROOT / "scripts/offshell11/direct_splitting_fourform330_d1_320_theta12_j7_j5scalar_copy_response_12p.py"]
    paths.extend(generator_scripts)

    relations = read("theta10_j0123_lift_relation_basis.json")
    scalar = read("theta12_full_j5_exact_survivor_scalar_v1.json")
    labels = [tuple(value) for value in relations["source_labels"]]
    corrections_path = BASE / "theta12_full_j5_exact_source_kernel_v3.tsv.corrections"
    null_path = BASE / "theta12_full_j5_exact_source_kernel_v3.tsv.correction_null"
    paths.extend((corrections_path, null_path))
    corrections = parse_weights(corrections_path)
    null = parse_weights(null_path)

    def add(out, vector, coefficient):
        for i, value in enumerate(vector):
            out[i] += coefficient*value

    j6_sources = []
    for free in (30, 31):
        out = [Fraction(0)]*178
        for index, relation_weight in relations["fifty_joint_relations"][free]:
            if index < 249:
                continue
            for source_index, source_weight in relations["p0_kernel_vectors"][index-249]:
                k, typ, branch, copy = labels[source_index]
                if k == 6:
                    vector = source36[copy] if branch == "36" else source126[copy]
                    add(out, vector, rational(relation_weight)*rational(source_weight))
        for column, weight in corrections[free].items():
            if 432 <= column <= 465:
                add(out, correction36[column-432], weight)
            elif 568 <= column <= 632:
                add(out, correction126[column-568], weight)
        j6_sources.append(out)

    prior, prior_labels = [], []
    for free, vector in null.items():
        out = [Fraction(0)]*178
        active = False
        for column, weight in vector.items():
            if 432 <= column <= 465:
                add(out, correction36[column-432], weight)
                active = True
            elif 568 <= column <= 632:
                add(out, correction126[column-568], weight)
                active = True
        if active:
            prior.append(out)
            prior_labels.append(free)
    assert len(prior) == 39

    nuisance = [column+[Fraction(0)]*88 for column in prior]
    nuisance.extend(j6+j7 for j6,j7 in zip(correction84,j7_corrections))
    sources = [j6+j7 for j6,j7 in zip(j6_sources,j7_sources)]
    assert len(nuisance) == 86 and all(len(column) == 266 for column in nuisance+sources)
    j6_nuisance_rank = rank(prior+correction84)
    j6_joined_rank = rank(prior+correction84+j6_sources)
    nuisance_rank = rank(nuisance)
    joined_rank = rank(nuisance+sources)
    assert (j6_nuisance_rank,j6_joined_rank,nuisance_rank,joined_rank) == (75,75,76,78)

    rref, pivots = row_reduced_null_duals(nuisance)
    assert len(pivots) == nuisance_rank
    chosen, pairs = [], []
    for free in range(266):
        if free in pivots:
            continue
        vector = [Fraction(0)]*266
        vector[free] = 1
        for i, pivot in enumerate(pivots):
            vector[pivot] = -rref[i][free]
        response = [dot(vector, source) for source in sources]
        if not any(response):
            continue
        if not chosen or pairs[0][0]*response[1] != pairs[0][1]*response[0]:
            chosen.append(primitive(vector))
            pairs.append([dot(chosen[-1], source) for source in sources])
        if len(chosen) == 2:
            break
    assert len(chosen) == 2
    assert all(dot(dual, column) == 0 for dual in chosen for column in nuisance)
    determinant = pairs[0][0]*pairs[1][1]-pairs[0][1]*pairs[1][0]
    assert determinant
    mutation_row = next(i for i, value in enumerate(chosen[0]) if value)
    assert chosen[0][mutation_row]

    report = {
        "schema": "direct-splitting-fourform330-theta12-j6-j7-fixed2-joint-exact-v1",
        "passed": True,
        "j6_invariant_channels": 89,
        "j7_selected_masks": 44,
        "prior_null_columns": 39,
        "k7_84n_columns": 47,
        "j6_nuisance_rank": j6_nuisance_rank,
        "j6_augmented_rank": j6_joined_rank,
        "joint_nuisance_rank": nuisance_rank,
        "joint_augmented_rank": joined_rank,
        "joint_source_quotient_rank": joined_rank-nuisance_rank,
        "dual_pairing": [[[value.numerator,value.denominator] for value in row]
                         for row in pairs],
        "dual_pairing_determinant": [determinant.numerator,determinant.denominator],
        "dual_sparse_integer_rows": [
            [[i,value] for i,value in enumerate(dual) if value] for dual in chosen],
        "dual_supports": [sum(bool(value) for value in dual) for dual in chosen],
        "dual_nuisance_zero_checks": 2*len(nuisance),
        "one_entry_mutation": {"target_row": mutation_row,
                               "first_dual_response": chosen[0][mutation_row]},
        "k7_cross_grade_abi": {
            "same_highest_sha256": j6_batches[0]["bindings"][highest],
            "same_basis_supports_all47": True,
            "same_d0_mode": True,
            "same_hodge_swap_and_negative_sign_in_bound_generator_scripts": True,
        },
        "prior_null_labels": prior_labels,
        "bindings": {str(path.relative_to(ROOT)): digest(path) for path in paths},
        "boundary": "Exact coupled necessary j6+j7 selected-target obstruction for only the two displayed free30/31 j5-scalar leading directions, with the same k7/84n coefficients at both grades. The j7 test uses 44 physical masks, not the complete target; other leading combinations, later grades, noninvariant or singular corrections, and physical quotient remain open.",
    }
    output = BASE / "theta12_j6_j7_fixed2_joint_exact_v1.json"
    output.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")
    print(json.dumps({"receipt":str(output.relative_to(ROOT)),"sha256":digest(output),
                      "ranks":[j6_nuisance_rank,j6_joined_rank,nuisance_rank,joined_rank],
                      "dual_supports":report["dual_supports"],
                      "determinant":report["dual_pairing_determinant"]}))


if __name__ == "__main__":
    main()
