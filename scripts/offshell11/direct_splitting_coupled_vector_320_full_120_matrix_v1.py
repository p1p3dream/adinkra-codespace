#!/usr/bin/env python3
"""Complete 15-column D5 three-form coupled-map and filtered scalar row."""

from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_endpoint_highest_kernels_v1 as endhigh
import direct_splitting_coupled_vector_320_endpoint_matrix_v1 as prior
import direct_splitting_coupled_vector_320_outer_next_highest_v1 as nexthigh
import direct_splitting_coupled_vector_320_inner_highest_v1 as innerhigh
import direct_splitting_coupled_vector_320_target_d5_covariance_v1 as covariance
import direct_splitting_coupled_vector_320_unit_column_join_v1 as primary
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_f1_probe as fock
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
from p06_selector_n1_128_right128_total768_highest import exact_kernel

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_full_120_matrix_v1.json"
END = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_endpoint_highest_kernels_v1.json"
NEXT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_outer_next_highest_v1.json"
END_MATRIX = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_endpoint_matrix_v1.json"
INNER = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_inner_highest_v1.json"
OUTER_MATRIX = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_outer_six_matrix_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def add(into, source, factor):
    for key, value in source.items():
        into[key] += factor * value


def sparse(source):
    return {key: value for key, value in source.items() if value}


def row_basis(rows):
    pivots = {}
    selected = []
    for index, raw in enumerate(rows):
        row = [Fraction(value) for value in raw]
        for lead, pivot in sorted(pivots.items()):
            scale = row[lead]
            if scale:
                row = [a - scale * b for a, b in zip(row, pivot)]
        lead = next((i for i, value in enumerate(row) if value), None)
        if lead is not None:
            scale = row[lead]
            pivots[lead] = [value / scale for value in row]
            selected.append(index)
    return pivots, selected


def determinant_mod(rows, prime):
    n = len(rows)
    work = [[value % prime for value in row] for row in rows]
    assert all(len(row) == n for row in work)
    determinant = 1
    for column in range(n):
        pivot = next((r for r in range(column, n)
                      if work[r][column]), None)
        if pivot is None:
            return 0
        if pivot != column:
            work[column], work[pivot] = work[pivot], work[column]
            determinant = -determinant
        value = work[column][column]
        determinant = determinant * value % prime
        inverse = pow(value, -1, prime)
        for r in range(column + 1, n):
            factor = work[r][column] * inverse % prime
            if factor:
                work[r] = [(a - factor * b) % prime
                           for a, b in zip(work[r], work[column])]
    return determinant % prime


def main():
    assert not OUT.exists()
    for path in (END, NEXT, INNER, END_MATRIX, OUTER_MATRIX):
        assert json.loads(path.read_text())["passed"]
    endblocks = json.loads(END.read_text())["blocks"]
    nextblocks = json.loads(NEXT.read_text())["blocks"]
    innerblocks = json.loads(INNER.read_text())["blocks"]
    g, c, _ = scalar.frame()
    gamma = [g[0]]
    metric = [1]
    for axis in range(1, 6):
        gamma.extend((g[axis] + g[axis + 5], g[axis] - g[axis + 5]))
        metric.extend((1, -1))
    dual = [c @ matrix @ (-c) for matrix in gamma]
    transport = cd.charge_dual()
    frame, _ = covariance.frame_change()
    pbw = fock.load_pbw()
    cache = {}
    raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
    raw[0] = c.astype(complex)
    vector_projected, _ = jet.project(raw, dual, metric)

    def matrices(axes):
        axes = tuple(axes)
        if axes not in cache:
            projected_sum = [np.zeros((32, 32), dtype=complex)
                             for _ in range(11)]
            bsum = np.zeros((32, 32), dtype=np.int64)
            for orth, coefficient in prior.null_form_to_orth16(axes):
                b, unprojected = jet.matrices(gamma, c, metric, orth)
                projected, _ = jet.project(unprojected, dual, metric)
                bsum += coefficient * b
                for axis in range(11):
                    projected_sum[axis] += coefficient * projected[axis]
            cache[axes] = bsum, projected_sum
        return cache[axes]

    def source_column(item):
        kind, axes, state = item
        if kind == "vector0":
            return (prior.projected_apply(vector_projected, state, transport),
                    {})
        b, projected = matrices(axes)
        return (prior.projected_apply(projected, state, transport),
                primary.scalar_action(b, state, transport))

    def null_spatial(orth_output):
        output = defaultdict(int)
        for (orth, alpha, state), value in orth_output.items():
            for null in range(1, 11):
                coefficient = frame[orth, null]
                if coefficient:
                    output[(null, alpha, state)] += int(coefficient) * value
        return sparse(output)

    source_lines = []
    for q in (-8, -6, -4, -2, 0, 2, 4, 6, 8):
        if abs(q) == 8:
            source_lines.append((f"q{q}-fourform", [
                (["fourform", [0, 1, 7, 8],
                  27030 if q > 0 else 38505], 1)
            ]))
            continue
        block = (endblocks if abs(q) == 6 else
                 nextblocks if abs(q) == 4 else innerblocks)[str(q)]
        for copy, vector in enumerate(block["source_highest_integer_basis"]):
            source_lines.append((f"q{q}-copy{copy}", [
                (item, coefficient)
                for item, coefficient in zip(block["source_basis"], vector)
                if coefficient
            ]))
    assert len(source_lines) == 15
    columns = []
    image_row = []
    source_stats = []
    for label, terms in source_lines:
            target = defaultdict(int)
            scalar_source = defaultdict(int)
            for item, coefficient in terms:
                local_target, local_scalar = source_column(item)
                add(target, local_target, coefficient)
                add(scalar_source, local_scalar, coefficient)
            null_target = null_spatial(sparse(target))
            assert all(fock.charge(key[2]) in
                       (-7, -5, -3, -1, 1, 3, 5, 7)
                       for key in null_target)
            columns.append(null_target)
            selected = 27039
            scalar_source = sparse(scalar_source)
            coordinate = prior.selected_image(scalar_source, pbw, selected)
            image_row.append(coordinate)
            source_stats.append({"label": label, "highest_support": len(terms),
                                 "target_raw_support": len(null_target),
                                 "scalar_source_support": len(scalar_source),
                                 "image_coordinate": coordinate})
            print(json.dumps(source_stats[-1]), flush=True)
    row_keys = sorted(set().union(*(set(column) for column in columns)))
    rows = [[column.get(key, 0) for column in columns]
            for key in row_keys]
    pivots, independent = row_basis(rows)
    rank = len(independent)
    augmented_rank = prior.exact_rank([rows[i] for i in independent] + [image_row])
    print(json.dumps({"diagnostic_rank": rank,
                      "by_charge": {str(q): len(row_basis([
                          row for key, row in zip(row_keys, rows)
                          if fock.charge(key[2]) == q
                      ])[1]) for q in (-7, -5, -3, -1, 1, 3, 5, 7)}}),
          flush=True)
    assert rank <= 14 and augmented_rank <= 15
    kernel_rank, kernel = exact_kernel(
        {key: {index: value for index, value in enumerate(row) if value}
         for key, row in zip(row_keys, rows)}, 15
    )
    assert kernel_rank == rank and len(kernel) == 15 - rank
    assert all(all(sum(a * b for a, b in zip(row, vector)) == 0
                   for row in rows) for vector in kernel)
    image_on_kernel = [sum(a * b for a, b in zip(image_row, vector))
                       for vector in kernel]
    assert any(image_on_kernel)
    independent_rows = [rows[i] for i in independent]
    _, rank_columns = row_basis([list(column)
                                 for column in zip(*independent_rows)])
    assert len(rank_columns) == rank
    augmented_rows = independent_rows + [image_row]
    _, augmented_columns = row_basis([list(column)
                                      for column in zip(*augmented_rows)])
    assert len(augmented_columns) == augmented_rank
    primes = (1000003, 1000033, 1000037)
    rank_minor_mod = [determinant_mod(
        [[row[column] for column in rank_columns]
         for row in independent_rows], prime) for prime in primes]
    augmented_minor_mod = [determinant_mod(
        [[row[column] for column in augmented_columns]
         for row in augmented_rows], prime) for prime in primes]
    assert any(rank_minor_mod) and any(augmented_minor_mod)
    result = {
        "schema": "coupled-vector-320-full-120-matrix-v1",
        "passed": True,
        "source_highest_columns": 15,
        "target_raw_spatial_rows": len(row_keys),
        "source_column_stats": source_stats,
        "filtered_image_selected_weight_row": image_row,
        "coupled_projected_rank": rank,
        "augmented_rank": augmented_rank,
        "scalar_row_outside_coupled_rowspace": augmented_rank > rank,
        "exact_kernel_basis": kernel,
        "filtered_image_on_kernel_basis": image_on_kernel,
        "independent_target_rows": [[list(row_keys[i]), rows[i]]
                                    for i in independent],
        "rank_minor_source_column_indices": rank_columns,
        "augmented_minor_source_column_indices": augmented_columns,
        "minor_primes": list(primes),
        "rank_minor_residues": rank_minor_mod,
        "augmented_minor_residues": augmented_minor_mod,
        "all_target_raw_rows": [[list(key), row]
                                for key, row in zip(row_keys, rows)],
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (END, NEXT, INNER, END_MATRIX, OUTER_MATRIX, cd.GAMMA,
                                      fock.PBW, Path(endhigh.__file__),
                                      Path(nexthigh.__file__), Path(innerhigh.__file__),
                                      Path(prior.__file__),
                                      Path(covariance.__file__), Path(primary.__file__),
                                      Path(jet.__file__), Path(scalar.__file__),
                                      Path(__file__))},
        "boundary": "Complete Spin10 120 highest-weight coupled equation at p=e0. A positive augmented rank proves nonzero generic scalar image for the specified coupled parent but not the null-fibre image lattice, gauge quotient, or off-shell irreducibility.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT),
                      "ranks": [rank, augmented_rank],
                      "target_rows": len(row_keys)}))


if __name__ == "__main__":
    main()
