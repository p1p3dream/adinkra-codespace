#!/usr/bin/env python3
"""Exact image of j0..3-neutral k0..4 corrections on two j4 rows."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

from direct_splitting_fourform330_d1_320_theta12_j0123_joint import insert

DIR = Path("results/direct_splitting_fourform330_d1_20261031")


def sha(path):
    return sha256(path.read_bytes()).hexdigest()


def q(value):
    return Fraction(*value)


def pq(value):
    return [value.numerator, value.denominator]


def main():
    paths = []
    def read(name):
        path = DIR / name
        paths.append(path)
        return json.loads(path.read_text())
    old = read("theta12_necessary_j012_rank.json")
    joint = read("theta12_j0123_42term_joint_36_84p_84n_126.json")
    j4 = read("theta12_adjoint_k4_84n_j4_16.json")
    old_index = {tuple(label): i for i, label in enumerate(old["source_labels"])}
    sectors = {}
    for k in (3,4):
        for branch in ("36", "84p", "84n", "126"):
            for target in ("16", "128"):
                sectors[k, branch, target] = read(f"theta12_adjoint_k{k}_{branch}_j3_{target}.json")
    columns = []
    labels = [tuple(label) for label in joint["source_labels"]]
    for label in labels:
        k, typ, branch, copy = label
        if k <= 3:
            col = [q(row[old_index[label]]) for row in old["matrix_rows"]]
        else:
            col = [Fraction(0)] * 160
        for target, count in (("16", 48), ("128", 68)):
            if k < 3:
                col += [Fraction(0)] * (2 * count)
            else:
                values = sectors[k, branch, target]["projected_d0_values_rational_pairs"][copy]
                assert len(values) == count
                col += [q(component) for pair in values for component in pair]
        assert len(col) == 392
        if k == 4 and branch == "84n":
            values = j4["projected_d0_values_rational_pairs"][copy]
            col += [q(values[r][0]) - q(values[r+36][0]) for r in (0,1)]
        else:
            col += [Fraction(0), Fraction(0)]
        columns.append(col)
    basis = []
    kernel = []
    for index, column in enumerate(columns):
        independent, relation = insert(basis, column[:392], {index: Fraction(1)})
        if not independent:
            assert relation is not None
            response = [sum(coefficient * columns[j][392+r] for j, coefficient in relation.items())
                        for r in (0,1)]
            kernel.append((relation, response))
    assert len(basis) == 185 and len(kernel) == 64
    first = next((x for x in kernel if x[1][0] or x[1][1]), None)
    assert first is not None
    second = next((x for x in kernel if x[1][0]*first[1][1]-x[1][1]*first[1][0]), None)
    assert second is not None
    determinant = first[1][0]*second[1][1]-first[1][1]*second[1][0]
    assert determinant
    exemplars = []
    for relation, response in (first, second):
        exemplars.append({"support": [[i,pq(c)] for i,c in sorted(relation.items()) if c],
                          "row_responses": [pq(x) for x in response]})
    result = {"schema": "theta12_j4_two_row_lower_kernel_v1", "passed": True,
              "source_columns": 249, "lower_rows": 392, "lower_rank": 185,
              "lower_kernel_dimension": 64, "two_row_image_rank": 2,
              "exemplars": exemplars, "response_determinant": pq(determinant),
              "bindings": {str(path): sha(path) for path in paths},
              "boundary": "The two k5-annihilating j4 row differences are reachable by j0..3-neutral k0..4 variations, here through k4/84n. Therefore these rows alone are not a no-lift obstruction; full j4 and other target grades remain open."}
    out = DIR / "theta12_j4_two_row_lower_kernel.json"
    out.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
    print(out, sha(out), pq(determinant), [len(x[0]) for x in (first,second)])


if __name__ == "__main__":
    main()
