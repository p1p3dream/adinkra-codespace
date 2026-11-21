#!/usr/bin/env python3
"""Exact D5 highest kernels in the two q=+/-6 source and q=+/-7 target blocks."""

from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_external_d5_roots_v1 as extroot
import direct_splitting_coupled_vector_320_spin10_120_endpoint_readout_v1 as endpoint
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_f1_probe as fock
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
from p06_selector_n1_128_right128_total768_highest import exact_kernel

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_endpoint_highest_kernels_v1.json"
BLOCK = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_spin10_120_block_v1.json"
FOCK_LIFT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_unit_fock_d5_lift_v1.json"
EXTERNAL = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_external_d5_roots_v1.json"
TARGET_JOIN = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_target_d5_covariance_v1.json"
HIGHEST = (2, 2, 2, 0, 0)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def spinor_weights(g) -> list[tuple[int, ...]]:
    cartans = [
        (g[axis] @ g[axis + 5] - g[axis + 5] @ g[axis])
        * (-1 if axis == 1 else 1)
        for axis in range(1, 6)
    ]
    assert all(
        np.array_equal(matrix, np.diag(np.diag(matrix)))
        for matrix in cartans
    )
    return [
        tuple(int(cartans[axis][label, label]) for axis in range(5))
        for label in range(32)
    ]


def add(*weights) -> tuple[int, ...]:
    return tuple(sum(weight[i] for weight in weights) for i in range(5))


def charge_masks(q: int) -> list[int]:
    return [mask for mask in range(1 << 16) if fock.charge(mask) == q]


def root_data(g, c):
    transport = np.zeros((32, 32), dtype=np.int64)
    for physical, (canonical, sign) in enumerate(cd.charge_dual()):
        transport[physical, canonical] = sign
    gram = transport.T @ (-c @ g[0]) @ transport
    assert np.array_equal(gram @ gram, np.eye(32, dtype=np.int64))
    # Include time-containing forms: the q=+/-4 and q=0 source copies
    # lie in the longitudinal three-form sector.
    forms = list(itertools.combinations(range(11), 4))
    result = []
    for pair, shift in zip(extroot.ROOT_PAIRS, extroot.ROOT_SHIFTS):
        spinor = g[pair[0]] @ g[pair[1]]
        vector = extroot.vector_root(spinor, g)
        reverse = defaultdict(list)
        for source in forms:
            for target, value in extroot.raise_form(source, vector).items():
                reverse[target].append((source, -4 * value))
        canonical = transport.T @ spinor @ transport
        coefficient = canonical @ gram
        assert np.array_equal(coefficient, -coefficient.T)
        terms = [
            (i, j, int(coefficient[i, j]))
            for i in range(32) for j in range(32) if coefficient[i, j]
        ]
        assert len(terms) == 8
        result.append((shift, spinor, vector, reverse, terms))
    return result


def fock_root(terms, mask: int) -> dict[int, int]:
    output = defaultdict(int)
    for left, right, value in terms:
        first, middle = fock.generator_action(right, mask)
        if first:
            second, target = fock.generator_action(left, middle)
            if second:
                output[target] += value * first * second
    return {key: value for key, value in output.items() if value}


def source_basis(q: int, masks: list[int]):
    result = [
        ("vector0", (), mask)
        for mask in masks if endpoint.fock_weight(mask) == HIGHEST
    ]
    for axes in itertools.combinations(range(1, 11), 4):
        source_weight = tuple(-value for value in extroot.form_weight(axes))
        for mask in masks:
            if add(source_weight, endpoint.fock_weight(mask)) == HIGHEST:
                result.append(("fourform", axes, mask))
    assert len(result) == 111
    return result


def target_basis(q: int, masks: list[int], spin_weights):
    result = [
        (axis, alpha, mask)
        for axis in range(1, 11)
        for alpha in range(32)
        for mask in masks
        if add(extroot.weight(axis), spin_weights[alpha],
               endpoint.fock_weight(mask)) == HIGHEST
    ]
    assert len(result) == 16
    return result


def source_root_image(item, data, fock_cache):
    kind, axes, mask = item
    shift, _, _, reverse, terms = data
    result = defaultdict(int)
    if kind == "fourform":
        for target_axes, coefficient in reverse.get(axes, ()):
            result[(kind, target_axes, mask)] += coefficient
    if mask not in fock_cache:
        fock_cache[mask] = fock_root(terms, mask)
    for target_mask, coefficient in fock_cache[mask].items():
        result[(kind, axes, target_mask)] += coefficient
    result = {key: value for key, value in result.items() if value}
    for target_kind, target_axes, target_mask in result:
        weight = endpoint.fock_weight(target_mask)
        if target_kind == "fourform":
            weight = add(
                tuple(-v for v in extroot.form_weight(target_axes)), weight
            )
        assert weight == add(HIGHEST, shift)
    return result


def target_root_image(item, data, spin_weights, fock_cache):
    axis, alpha, mask = item
    shift, spinor, vector, _, terms = data
    result = defaultdict(int)
    if axis in vector:
        target, value = vector[axis]
        result[(target, alpha, mask)] += 4 * value
    for beta in range(32):
        value = spinor[beta, alpha]
        if value:
            result[(axis, beta, mask)] += 4 * int(value)
    if mask not in fock_cache:
        fock_cache[mask] = fock_root(terms, mask)
    for target, value in fock_cache[mask].items():
        result[(axis, alpha, target)] += value
    result = {key: value for key, value in result.items() if value}
    for target_axis, target_alpha, target_mask in result:
        assert add(
            extroot.weight(target_axis), spin_weights[target_alpha],
            endpoint.fock_weight(target_mask)
        ) == add(HIGHEST, shift)
    return result


def highest_kernel(basis, data, action, *extra):
    rows = defaultdict(dict)
    for index, item in enumerate(basis):
        for root_index, root in enumerate(data):
            cache = {}
            for target, coefficient in action(item, root, *extra, cache).items():
                rows[(root_index, target)][index] = coefficient
    rank, kernel = exact_kernel(rows, len(basis))
    for vector in kernel:
        assert all(
            sum(coefficient * vector[index]
                for index, coefficient in row.items()) == 0
            for row in rows.values()
        )
    return rows, rank, kernel


def main() -> None:
    assert not OUT.exists()
    for path in (BLOCK, FOCK_LIFT, EXTERNAL, TARGET_JOIN):
        assert json.loads(path.read_text())["passed"]
    g, c, _ = scalar.frame()
    data = root_data(g, c)
    spin_weights = spinor_weights(g)
    report_blocks = {}
    for sign in (-1, 1):
        source_q, target_q = sign * 6, sign * 7
        sb = source_basis(source_q, charge_masks(source_q))
        tb = target_basis(target_q, charge_masks(target_q), spin_weights)
        sr, srank, skernel = highest_kernel(sb, data, source_root_image)
        tr, trank, tkernel = highest_kernel(
            tb, data, target_root_image, spin_weights
        )
        assert (srank, len(skernel), trank, len(tkernel)) == (108, 3, 14, 2)
        report_blocks[str(source_q)] = {
            "source_charge": source_q,
            "target_charge": target_q,
            "source_weight_columns": len(sb),
            "source_root_rows": len(sr),
            "source_root_rank": srank,
            "source_highest_dimension": len(skernel),
            "source_basis": [[kind, list(axes), mask] for kind, axes, mask in sb],
            "source_highest_integer_basis": skernel,
            "target_weight_columns": len(tb),
            "target_root_rows": len(tr),
            "target_root_rank": trank,
            "target_highest_dimension": len(tkernel),
            "target_basis": [list(item) for item in tb],
            "target_highest_integer_basis": tkernel,
        }
    result = {
        "schema": "coupled-vector-320-endpoint-highest-kernels-v1",
        "passed": True,
        "doubled_D5_highest_weight": list(HIGHEST),
        "blocks": report_blocks,
        "input_sha256": {
            str(path.relative_to(ROOT)): sha(path)
            for path in (
                BLOCK, FOCK_LIFT, EXTERNAL, TARGET_JOIN, cd.GAMMA,
                Path(extroot.__file__), Path(endpoint.__file__),
                Path(scalar.__file__), Path(fock.__file__),
                Path(cd.__file__), Path(__file__)
            )
        },
        "boundary": "Exact source and target highest-weight bases for q=+/-6 to q=+/-7 only. Coupled-map entries, image row and global 14-by-15 rank are not computed.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "receipt": str(OUT.relative_to(ROOT)),
        "sha256": sha(OUT),
        "blocks": {
            key: [value["source_highest_dimension"],
                  value["target_highest_dimension"]]
            for key, value in report_blocks.items()
        }
    }))


if __name__ == "__main__":
    main()
