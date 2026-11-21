#!/usr/bin/env python3
"""Complete restricted response on the six outer charge source highest lines."""

from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_endpoint_highest_kernels_v1 as endhigh
import direct_splitting_coupled_vector_320_endpoint_matrix_v1 as prior
import direct_splitting_coupled_vector_320_outer_next_highest_v1 as nexthigh
import direct_splitting_coupled_vector_320_target_d5_covariance_v1 as covariance
import direct_splitting_coupled_vector_320_unit_column_join_v1 as primary
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_f1_probe as fock
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
from p06_selector_n1_128_right128_total768_highest import exact_kernel

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_outer_six_matrix_v1.json"
END = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_endpoint_highest_kernels_v1.json"
NEXT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_outer_next_highest_v1.json"
END_MATRIX = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_endpoint_matrix_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def add(into, source, factor):
    for key, value in source.items():
        into[key] += factor * value


def sparse(source):
    return {key: value for key, value in source.items() if value}


def main():
    assert not OUT.exists()
    for path in (END, NEXT, END_MATRIX):
        assert json.loads(path.read_text())["passed"]
    endblocks = json.loads(END.read_text())["blocks"]
    nextblocks = json.loads(NEXT.read_text())["blocks"]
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

    report = {}
    for sign in (-1, 1):
        q4, q6, q8 = sign * 4, sign * 6, sign * 8
        outer = nextblocks[str(q4)]
        inner = endblocks[str(q6)]
        basis = outer["source_basis"] + inner["source_basis"] + [
            ["fourform", [0, 1, 7, 8], 27030 if sign == 1 else 38505]
        ]
        width = len(basis)
        vectors = [v + [0] * (width - len(v))
                   for v in outer["source_highest_integer_basis"]]
        vectors += [[0] * len(outer["source_basis"]) + v + [0]
                    for v in inner["source_highest_integer_basis"]]
        vectors.append([0] * (width - 1) + [1])
        assert len(vectors) == 6
        columns = []
        image_row = []
        for vector in vectors:
            target = defaultdict(int)
            scalar_source = defaultdict(int)
            for index, coefficient in enumerate(vector):
                if coefficient:
                    local_target, local_scalar = source_column(basis[index])
                    add(target, local_target, coefficient)
                    add(scalar_source, local_scalar, coefficient)
            null_target = null_spatial(sparse(target))
            assert all(fock.charge(key[2]) in
                       (sign * 3, sign * 5, sign * 7) for key in null_target)
            columns.append(null_target)
            selected = 27039
            scalar_source = sparse(scalar_source)
            coordinate = prior.selected_image(scalar_source, pbw, selected)
            _, all_image = primary.full_image(scalar_source, pbw)
            assert coordinate == all_image.get(selected, 0)
            image_row.append(coordinate)
        row_keys = sorted(set().union(*(set(column) for column in columns)))
        rows = [[column.get(key, 0) for column in columns]
                for key in row_keys]
        rank = prior.exact_rank(rows)
        augmented_rank = prior.exact_rank(rows + [image_row])
        independent = []
        for index, row in enumerate(rows):
            if prior.exact_rank([rows[i] for i in independent] + [row]) > len(independent):
                independent.append(index)
        assert len(independent) == rank
        minor = prior.determinant([rows[i] for i in independent]) if rank == 6 else None
        witness_rank, witness_basis = exact_kernel(
            {key: {index: value for index, value in enumerate(row) if value}
             for key, row in zip(row_keys, rows)}, 6
        )
        assert witness_rank == rank and len(witness_basis) == 6 - rank
        assert all(sum(a * b for a, b in zip(image_row, witness)) != 0
                   for witness in witness_basis)
        augmented_minor = (prior.determinant(
            [rows[i] for i in independent] + [image_row])
            if rank == 5 and augmented_rank == 6 else None)
        if augmented_minor is not None:
            assert augmented_minor != 0
        direct_witnesses = []
        for witness in witness_basis:
            orth_target = defaultdict(int)
            scalar_witness = defaultdict(int)
            for copy, scale in enumerate(witness):
                if not scale:
                    continue
                for index, coefficient in enumerate(vectors[copy]):
                    if coefficient:
                        local_target, local_scalar = source_column(basis[index])
                        add(orth_target, local_target, scale * coefficient)
                        add(scalar_witness, local_scalar, scale * coefficient)
            orth_target = sparse(orth_target)
            assert not orth_target
            scalar_witness = sparse(scalar_witness)
            _, image_witness = primary.full_image(scalar_witness, pbw)
            assert image_witness.get(27039, 0) == sum(
                a * b for a, b in zip(image_row, witness)
            )
            assert image_witness
            direct_witnesses.append({
                "highest_copy_coefficients": witness,
                "direct_full_orthonormal_352_target_nonzero_keys": 0,
                "scalar_source_nonzero_states": len(scalar_witness),
                "full_filtered_image_nonzero_states": len(image_witness),
                "full_filtered_image": [[key, value]
                                        for key, value in sorted(image_witness.items())],
            })
        report[str(sign)] = {
            "source_charges": [q4, q6, q8],
            "target_charges": [sign * 3, sign * 5, sign * 7],
            "source_highest_columns": 6,
            "source_column_groups": ["q4-fourform-a", "q4-fourform-b",
                                     "q6-vector0", "q6-fourform-a",
                                     "q6-fourform-b", "q8-fourform"],
            "nonzero_spatial_target_rows": len(row_keys),
            "target_raw_rows": [[list(key), row]
                                for key, row in zip(row_keys, rows)],
            "filtered_image_selected_weight_row": image_row,
            "complete_restricted_projected_rank": rank,
            "complete_restricted_augmented_rank": augmented_rank,
            "scalar_row_outside_restricted_rowspace": augmented_rank > rank,
            "independent_row_indices": independent,
            "nonzero_full_column_minor": minor,
            "augmented_nonzero_minor": augmented_minor,
            "direct_exact_kernel_witnesses": direct_witnesses,
        }
    result = {
        "schema": "coupled-vector-320-outer-six-matrix-v1",
        "passed": True,
        "blocks": report,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (END, NEXT, END_MATRIX, cd.GAMMA,
                                      fock.PBW, Path(endhigh.__file__),
                                      Path(nexthigh.__file__), Path(prior.__file__),
                                      Path(covariance.__file__), Path(primary.__file__),
                                      Path(jet.__file__), Path(scalar.__file__),
                                      Path(__file__))},
        "boundary": "Complete response on six outer charge source highest lines for each sign at p=e0. A direct full-352 target zero has nonzero filtered image there. Covariant generic continuation, the null-fibre image lattice, gauge quotient, and off-shell irreducibility remain open.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT),
                      "ranks": {q: [v["complete_restricted_projected_rank"],
                                    v["complete_restricted_augmented_rank"]]
                                for q, v in report.items()}}))


if __name__ == "__main__":
    main()
