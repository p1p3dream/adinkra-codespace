#!/usr/bin/env python3
"""Exact charge-end 120 coupled-map columns and filtered scalar readout."""

from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_endpoint_highest_kernels_v1 as highest
import direct_splitting_coupled_vector_320_spin10_120_endpoint_readout_v1 as endpoint
import direct_splitting_coupled_vector_320_target_d5_covariance_v1 as covariance
import direct_splitting_coupled_vector_320_unit_column_join_v1 as primary
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_f1_probe as fock
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_endpoint_matrix_v1.json"
HIGHEST = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_endpoint_highest_kernels_v1.json"
ENDPOINT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_spin10_120_endpoint_readout_v1.json"
TARGET = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_target_d5_covariance_v1.json"
E6 = 87178291200


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def null_form_to_orth16(axes):
    """Return 16 times the null coefficient form in Cartesian axes."""
    terms = [((), 16)]
    for axis in axes:
        if axis == 0:
            choices = [(0, 1)]
        else:
            index = axis if axis <= 5 else axis - 5
            choices = [(2 * index - 1, 1),
                       (2 * index, 1 if axis <= 5 else -1)]
        expanded = defaultdict(int)
        for existing, coefficient in terms:
            for orth, sign in choices:
                if orth in existing:
                    continue
                sequence = existing + (orth,)
                inversions = sum(sequence[i] > sequence[j]
                                 for i in range(len(sequence))
                                 for j in range(i + 1, len(sequence)))
                sorted_axes = tuple(sorted(sequence))
                expanded[sorted_axes] += coefficient * sign * (-1 if inversions & 1 else 1)
        terms = [(key, value // (2 if axis else 1))
                 for key, value in expanded.items()]
    return [(axes, coefficient) for axes, coefficient in terms if coefficient]


def projected_apply(projected, state, transport):
    return endpoint.projected_source_column(projected, state, transport)


def selected_image(scalar_source, pbw, selected):
    states, starts, sizes, offsets, matrix = pbw
    inverse = {state: index for index, state in enumerate(states)}
    row = inverse[selected]
    first = starts[row]
    total = 0
    for state, coefficient in scalar_source.items():
        index = inverse[state]
        if starts[index] != first:
            continue
        raw = matrix[offsets[row] + index - first]
        assert raw % 256 == 0
        total += coefficient * (raw // 256 + (660 if state == selected else 0))
    return E6 * total


def accumulate(into, source, factor):
    for key, value in source.items():
        into[key] += factor * value


def sparse(into):
    return {key: value for key, value in into.items() if value}


def exact_rank(rows):
    work = [[Fraction(value) for value in row] for row in rows]
    if not work:
        return 0
    rank = 0
    for column in range(len(work[0])):
        pivot = next((r for r in range(rank, len(work))
                      if work[r][column]), None)
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        scale = work[rank][column]
        work[rank] = [value / scale for value in work[rank]]
        for r in range(rank + 1, len(work)):
            scale = work[r][column]
            if scale:
                work[r] = [a - scale * b for a, b in zip(work[r], work[rank])]
        rank += 1
    return rank


def determinant(rows):
    work = [[Fraction(value) for value in row] for row in rows]
    n = len(work)
    assert all(len(row) == n for row in work)
    sign = 1
    value = Fraction(1)
    for column in range(n):
        pivot = next((row for row in range(column, n)
                      if work[row][column]), None)
        if pivot is None:
            return 0
        if pivot != column:
            work[column], work[pivot] = work[pivot], work[column]
            sign = -sign
        scale = work[column][column]
        value *= scale
        for row in range(column + 1, n):
            factor = work[row][column] / scale
            if factor:
                work[row] = [a - factor * b for a, b in
                             zip(work[row], work[column])]
    assert value.denominator == 1
    return sign * value.numerator


def main():
    assert not OUT.exists()
    for path in (HIGHEST, ENDPOINT, TARGET):
        assert json.loads(path.read_text())["passed"]
    g, c, _ = scalar.frame()
    gamma = [g[0]]
    metric = [1]
    for axis in range(1, 6):
        gamma.extend((g[axis] + g[axis + 5], g[axis] - g[axis + 5]))
        metric.extend((1, -1))
    dual = [c @ x @ (-c) for x in gamma]
    transport = cd.charge_dual()
    frame, _ = covariance.frame_change()
    pbw = fock.load_pbw()
    blocks = json.loads(HIGHEST.read_text())["blocks"]
    form_cache = {}
    vector_raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
    vector_raw[0] = c.astype(complex)
    vector_projected, _ = jet.project(vector_raw, dual, metric)
    assert all(np.all(np.isreal(matrix)) for matrix in vector_projected)

    def form_matrices(axes):
        axes = tuple(axes)
        if axes not in form_cache:
            projected_sum = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
            bsum = np.zeros((32, 32), dtype=np.int64)
            for orth, coefficient in null_form_to_orth16(axes):
                b, unprojected = jet.matrices(gamma, c, metric, orth)
                projected, _ = jet.project(unprojected, dual, metric)
                bsum += coefficient * b
                for axis in range(11):
                    projected_sum[axis] += coefficient * projected[axis]
            assert all(np.all(np.isreal(matrix)) for matrix in projected_sum)
            form_cache[axes] = (bsum, projected_sum)
        return form_cache[axes]

    def source_column(item):
        kind, axes, state = item
        if kind == "vector0":
            return projected_apply(vector_projected, state, transport), {}
        b, projected = form_matrices(axes)
        output = projected_apply(projected, state, transport)
        if tuple(axes) == (0, 1, 7, 8) and state in (27030, 38505):
            control = covariance.source_column(state, gamma, c, metric,
                                               dual, transport)
            assert output == {key: 2 * value for key, value in control.items()}
        return output, primary.scalar_action(b, state, transport)

    def null_output(orth_output):
        output = defaultdict(int)
        for (orth, alpha, state), value in orth_output.items():
            for null in range(1, 11):
                if frame[orth, null]:
                    output[(null, alpha, state)] += int(frame[orth, null]) * value
        return sparse(output)

    report = {}
    for sign in (-1, 1):
        q = sign * 6
        block = blocks[str(q)]
        source_basis = block["source_basis"]
        extreme_state = 27030 if sign == 1 else 38505
        extreme_axes = (0, 1, 7, 8)
        source_basis.append(["fourform", list(extreme_axes), extreme_state])
        source_vectors = [row + [0] for row in
                          block["source_highest_integer_basis"]]
        source_vectors.append([0] * len(source_basis))
        source_vectors[-1][-1] = 1
        columns = []
        inward_columns = []
        scalar_readout = []
        target_basis = [tuple(row) for row in block["target_basis"]]
        target_set = set(target_basis)
        target_vectors = block["target_highest_integer_basis"]
        selected = 27039
        for vector in source_vectors:
            projected = defaultdict(int)
            scalar_column = defaultdict(int)
            for index, coefficient in enumerate(vector):
                if not coefficient:
                    continue
                target, local_scalar = source_column(source_basis[index])
                accumulate(projected, target, coefficient)
                accumulate(scalar_column, local_scalar, coefficient)
            output = null_output(sparse(projected))
            on_charge = {key: value for key, value in output.items()
                         if fock.charge(key[2]) == sign * 7}
            inward = {key: value for key, value in output.items()
                      if fock.charge(key[2]) == sign * 5}
            assert len(on_charge) + len(inward) == len(output)
            assert set(on_charge).issubset(target_set)
            assert all(endpoint.fock_weight(key[2]) ==
                       tuple(highest.HIGHEST[i] - highest.extroot.weight(key[0])[i]
                             - highest.spinor_weights(g)[key[1]][i]
                             for i in range(5)) for key in on_charge)
            coordinates = [on_charge.get(key, 0) for key in target_basis]
            # Every output is in the two-dimensional highest target span.
            if exact_rank(target_vectors + [coordinates]) != 2:
                raise AssertionError((q, len(columns), len(on_charge),
                                      exact_rank(target_vectors + [coordinates]),
                                      coordinates, target_vectors))
            columns.append(coordinates)
            inward_columns.append(inward)
            scalar_source = sparse(scalar_column)
            image_coordinate = selected_image(scalar_source, pbw, selected)
            _, full_image = primary.full_image(scalar_source, pbw)
            assert image_coordinate == full_image.get(selected, 0)
            assert all(endpoint.fock_weight(state) == highest.HIGHEST
                       for state in full_image)
            scalar_readout.append(image_coordinate)
        matrix = [list(row) for row in zip(*columns)]
        rank = exact_rank(matrix)
        augmented_rank = exact_rank(matrix + [scalar_readout])
        inward_basis = sorted(set().union(*(set(col) for col in inward_columns)))
        inward_rows = [[col.get(key, 0) for col in inward_columns]
                       for key in inward_basis]
        full_rows = matrix + inward_rows
        full_rank = exact_rank(full_rows)
        full_augmented_rank = exact_rank(full_rows + [scalar_readout])
        independent = []
        for row_index, row in enumerate(full_rows):
            if exact_rank([full_rows[i] for i in independent] + [row]) > len(independent):
                independent.append(row_index)
        assert len(independent) == full_rank == 4
        minor = determinant([full_rows[i] for i in independent])
        assert minor != 0
        report[str(q)] = {
            "source_highest_columns": 4,
            "target_weight_rows": len(target_basis),
            "target_highest_rows": 2,
            "target_charge": sign * 7,
            "source_column_order": ["q6-vector0", "q6-fourform-a", "q6-fourform-b", "q8-fourform"],
            "target_raw_weight_basis": [list(item) for item in target_basis],
            "projected_matrix_raw_weight_rows": matrix,
            "filtered_image_selected_weight_row": scalar_readout,
            "projected_rank": rank,
            "augmented_rank": augmented_rank,
            "scalar_row_outside_local_target_rowspace": augmented_rank > rank,
            "inward_target_charge": sign * 5,
            "inward_target_nonzero_raw_rows": len(inward_rows),
            "inward_target_raw_rows": [[list(key), row]
                                       for key, row in zip(inward_basis, inward_rows)],
            "complete_restricted_projected_rank": full_rank,
            "complete_restricted_augmented_rank": full_augmented_rank,
            "scalar_row_outside_complete_restricted_rowspace": full_augmented_rank > full_rank,
            "complete_restricted_nonzero_minor_row_indices": independent,
            "complete_restricted_nonzero_minor": minor,
            "full_scalar_source_coordinate": selected,
        }
    result = {
        "schema": "coupled-vector-320-endpoint-matrix-v1",
        "passed": True,
        "blocks": report,
        "operator_normalization": "Every null external four-form is multiplied by 16 before Cartesian assembly; vector source uses raw time component C.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (HIGHEST, ENDPOINT, TARGET, cd.GAMMA, fock.PBW,
                          Path(highest.__file__), Path(endpoint.__file__),
                          Path(covariance.__file__), Path(primary.__file__),
                          Path(jet.__file__), Path(scalar.__file__), Path(__file__))},
        "boundary": "Complete coupled response of the restricted q=+/-8,+/-6 source highest subspace to q=+/-7,+/-5, not the unrestricted 14-by-15 matrix. An augmented-rank increase on the complete restricted response is a generic scalar-image witness; no increase does not exclude the other source sectors.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "block_ranks": {q: [v["projected_rank"], v["augmented_rank"]]
                                      for q, v in report.items()}}))


if __name__ == "__main__":
    main()
