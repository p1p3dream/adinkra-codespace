#!/usr/bin/env python3
"""Exact small minors for the raw W1408 constant and first-jet source orders."""

import hashlib
import itertools
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from certify_charge_channel_basis import product
from direct_splitting_p04_w320_projected_gauge_rank_search import insert_mod
from p04_new_fermion1408_hook429_probe_v2 import ETA, G, projector
from p04_new_fermion1408_hook_fixed_rank import projected_hook_basis
from p04_aux_hook3_projector_independent_audit import column as hook3_euclidean_column
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
INVENTORY = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion_rep_independent_audit.json"
OUT = BASE / "w1408_raw_source_hom_span_v1.json"
PAIRS = list(itertools.combinations(range(11), 2))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parity(axes):
    return -1 if sum(axes[i] > axes[j]
                     for i in range(len(axes)) for j in range(i + 1, len(axes))) % 2 else 1


def exterior_delta(axes, ordered):
    return parity(axes) if len(set(axes)) == len(axes) and tuple(sorted(axes)) == ordered else 0


def hook_basis(rank, vector, exterior):
    """Integral Lorentz-signature Young/trace projector on a tensor unit."""
    out = []
    for index, (i, axes) in enumerate(gate.INDEX[f"hook{rank}"]):
        value = rank * (12 - rank) * ETA[vector] * (i == vector) * exterior_delta(axes, exterior)
        for position, axis in enumerate(axes):
            remaining = axes[:position] + axes[position + 1:]
            value += (12 - rank) * ((-1) ** position) * ETA[vector] * (
                axis == vector) * exterior_delta((i,) + remaining, exterior)
            if i == axis:
                value -= (rank + 1) * ((-1) ** position) * ETA[i] * (
                    exterior_delta((vector,) + remaining, exterior))
        if value:
            out.append((index, value))
    return out


def source(name, terms, charge, order, momentum=0):
    raw = defaultdict(int)
    swapped = tuple("y" if label == "x" else "x" if label == "y" else label
                    for label in order)
    for index, coefficient in terms:
        indices = gate.INDEX[name][index]
        orientations = (indices, indices[::-1]) if name == "hook1" and indices[0] != indices[1] else (indices,)
        for oriented in orientations:
            for a, b in PAIRS:
                factors = {"x": G[a], "y": G[b], "p": G[momentum]}
                metric = ETA[a] * ETA[b]
                if name.startswith("form"):
                    factors["A"] = gate.word(G, oriented)
                    for axis in oriented:
                        metric *= ETA[axis]
                elif name == "hook1":
                    i, axis = oriented
                    factors["i"] = G[i]
                    factors["A"] = G[axis]
                    metric *= ETA[i] * ETA[axis]
                else:
                    i, exterior = oriented
                    factors["i"] = G[i]
                    factors["A"] = gate.word(G, exterior)
                    metric *= ETA[i]
                    for axis in exterior:
                        metric *= ETA[axis]
                for sequence, orientation in ((order, 1), (swapped, -1)):
                    action = gate.IDENTITY
                    for label in sequence:
                        action = product(action, factors[label])
                    spin, sign = action[charge]
                    raw[a, b, spin] += orientation * coefficient * metric * sign
    return projector({key: value for key, value in raw.items() if value})


def determinant(matrix):
    n = len(matrix)
    total = 0
    for permutation in itertools.permutations(range(n)):
        inversions = sum(permutation[i] > permutation[j]
                         for i in range(n) for j in range(i + 1, n))
        term = -1 if inversions % 2 else 1
        for row in range(n):
            term *= matrix[row][permutation[row]]
        total += term
    return total


def input_samples(name):
    if name == "form1":
        return [("form1:0:charge0", [(0, 1)], 0),
                ("form1:1:charge0", [(1, 1)], 0)]
    if name == "form2":
        return [("form2:0:charge0", [(0, 1)], 0),
                ("form2:10:charge0", [(10, 1)], 0)]
    if name == "form3":
        return [("form3:0:charge0", [(0, 1)], 0),
                ("form3:45:charge0", [(45, 1)], 0)]
    if name == "hook1":
        terms = [(index, value) for _, index, value in gate.sources("hook1", 0, 0)]
        return [("hook1:X0:epsilon0:beta0:charge0", terms, 0)]
    rank = int(name[-1])
    first = tuple(range(1, rank + 1))
    second = (0,) + tuple(range(2, rank + 1))
    return [(f"{name}:P({0};{first}):charge0", hook_basis(rank, 0, first), 0),
            (f"{name}:P({1};{second}):charge0", hook_basis(rank, 1, second), 0)]


def span(name, degree, expected):
    factors = (("A", "x", "y") if name.startswith("form")
               else ("i", "A", "x", "y"))
    if degree == 1:
        factors += ("p",)
    orders = list(itertools.permutations(factors))
    basis = {}
    witnesses = []
    for descriptor, terms, charge in input_samples(name):
        images = [source(name, terms, charge, order) for order in orders]
        keys = set().union(*(set(image) for image in images))
        for coordinate in sorted(keys):
            row = []
            for image in images:
                value = image.get(coordinate, 0) * 180
                assert value.denominator == 1
                row.append(int(value))
            pivot = insert_mod(basis, row)
            if pivot is not None:
                witnesses.append({"input": descriptor,
                                  "output_coordinate": list(coordinate),
                                  "pivot_order": pivot, "row": row})
            if len(basis) == expected:
                pivots = sorted(basis)
                minor = determinant([[item["row"][pivot] for pivot in pivots]
                                     for item in witnesses])
                assert minor % 1000000007 != 0
                return {"Hom_dimension": expected,
                        "raw_order_count": len(orders),
                        "raw_orders": [list(order) for order in orders],
                        "exact_minor": str(minor),
                        "pivot_columns": pivots,
                        "witness_rows": witnesses,
                        "source_rank": expected}
    raise AssertionError((name, degree, len(basis), expected))


def main():
    assert not OUT.exists()
    inventory = json.loads(INVENTORY.read_text())
    assert inventory["passed"]
    # The rank-two projector matches the separate 429-dimensional construction.
    for vector, exterior in ((0, (1, 2)), (1, (0, 2))):
        actual = {(gate.INDEX["hook2"][index][0],
                   *gate.INDEX["hook2"][index][1]): value
                  for index, value in hook_basis(2, vector, exterior)}
        assert actual == projected_hook_basis(vector, *exterior)
    # On all-spatial indices the Lorentz formula reduces to the audited
    # Euclideanized 1430-dimensional hook projector.
    actual = {gate.INDEX["hook3"][index]: value
              for index, value in hook_basis(3, 1, (2, 3, 4))}
    assert actual == hook3_euclidean_column(1, (2, 3, 4))
    projector_kernel_checks = 0
    for rank in (2, 3):
        for vector, exterior in ((0, tuple(range(1, rank + 1))),
                                 (1, (0,) + tuple(range(2, rank + 1)))):
            image = {gate.INDEX[f"hook{rank}"][index]: value
                     for index, value in hook_basis(rank, vector, exterior)}

            def value(i, axes):
                if len(set(axes)) < rank:
                    return 0
                return exterior_delta(axes, tuple(sorted(axes))) * image.get(
                    (i, tuple(sorted(axes))), 0)

            for quad in itertools.combinations(range(11), rank + 1):
                assert sum(((-1) ** position) * value(axis,
                    quad[:position] + quad[position + 1:])
                    for position, axis in enumerate(quad)) == 0
                projector_kernel_checks += 1
            for remaining in itertools.combinations(range(11), rank - 1):
                assert sum(ETA[axis] * value(axis, (axis,) + remaining)
                           for axis in range(11)) == 0
                projector_kernel_checks += 1
    checks = {}
    counts = {"form1": (0, 1), "form2": (1, 2), "form3": (1, 3),
              "hook1": (0, 1), "hook2": (1, 3), "hook3": (1, 4)}
    type_name = {"form1": "form11", "form2": "form55",
                 "form3": "form165"}
    for name, (constant, linear) in counts.items():
        source_type = type_name.get(name, name)
        row = inventory["Hom_rows"][source_type]
        assert row["constant_Hom"]["gamma_traceless_twoform_spinor1408"] == constant
        assert row["momentum_linear_Hom"]["gamma_traceless_twoform_spinor1408"] == linear
        for degree, expected in ((0, constant), (1, linear)):
            if expected:
                checks[f"{name}:degree{degree}"] = span(name, degree, expected)
    assert 2 * (1 + 2 + 3) + 1 + 3 + 4 == 20
    assert 2 * (1 + 1) + 1 + 1 == 6
    report = {
        "schema": "direct-p04-w1408-raw-source-hom-span-v1",
        "passed": True,
        "degree_one_Hom_across_auxiliary_copies": 20,
        "constant_Hom_across_auxiliary_copies": 6,
        "per_type_exact_minors": checks,
        "hook2_projector_reference_checks": 2,
        "hook3_spatial_projector_reference_check": True,
        "projected_hook_wedge_and_metric_trace_checks": projector_kernel_checks,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (INVENTORY, Path(gate.__file__),
                                      Path(__file__),
                                      ROOT / "scripts/offshell11/p04_new_fermion1408_hook429_probe_v2.py",
                                      ROOT / "scripts/offshell11/p04_new_fermion1408_hook_fixed_rank.py",
                                      ROOT / "scripts/offshell11/p04_aux_hook3_projector_independent_audit.py")},
        "scope": "Nonzero exact minors on actual projected form, STF and Young-hook inputs attain every B5 constant and first-jet W1408 source Hom bound. The antisymmetrized raw Clifford orders are Lorentz tensor constructions. This spans the specified auxiliary-to-W1408 first-jet source class, not altered arrows or higher derivative maps.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), {key: value["exact_minor"] for key, value in checks.items()})


if __name__ == "__main__":
    main()
