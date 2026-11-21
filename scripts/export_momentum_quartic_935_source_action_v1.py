#!/usr/bin/env python3
"""Export the exact B5 action on Sym^4(V) and its harmonic trace map.

This is a convention/action export only.  It does not construct the exterior
target, choose PBW paths, or claim the 935-dimensional source-target join.
"""

from __future__ import annotations

import hashlib
import json
import struct
from itertools import combinations, combinations_with_replacement
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
REFERENCE = ROOT / "src/eleven_dimensional_second_momentum_remaining_recouplings.rs"
REFERENCE_SHA256 = "5ad56c0c2f1e74598f914f20e2219e8d872791ea2cd53f076a955c5d4ae1ff27"
OUT = ROOT / "results/momentum_quartic_935_source_action_v1"

VECTOR_DIMENSION = 11
ROOTS = 5
WEIGHTS = []
for axis in range(ROOTS):
    positive = [0] * ROOTS
    negative = [0] * ROOTS
    positive[axis] = 2
    negative[axis] = -2
    WEIGHTS.extend((tuple(positive), tuple(negative)))
WEIGHTS.append((0, 0, 0, 0, 0))


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def vector_action(index: int, root: int, raising: bool) -> tuple[int, int] | None:
    """Port the pinned canonical vector-weight action literally."""
    weight = WEIGHTS[index]
    target = list(weight)
    if raising:
        if root < 4:
            if weight[root] == 0 and weight[root + 1] == 2:
                target[root], target[root + 1] = 2, 0
            elif weight[root] == -2 and weight[root + 1] == 0:
                target[root], target[root + 1] = 0, -2
            else:
                return None
            return WEIGHTS.index(tuple(target)), 1
        if weight == (0, 0, 0, 0, 0):
            target[4] = 2
            return WEIGHTS.index(tuple(target)), 2
        if weight[4] == -2:
            return 10, 1
        return None
    if root < 4:
        if weight[root] == 2:
            target[root], target[root + 1] = 0, 2
        elif weight[root + 1] == -2:
            target[root], target[root + 1] = -2, 0
        else:
            return None
        return WEIGHTS.index(tuple(target)), 1
    if weight[4] == 2:
        return 10, 1
    if weight == (0, 0, 0, 0, 0):
        target[4] = -2
        return WEIGHTS.index(tuple(target)), 2
    return None


def symmetric_action(
    basis: list[tuple[int, ...]], root: int, raising: bool
) -> list[dict[int, int]]:
    index = {entry: ordinal for ordinal, entry in enumerate(basis)}
    columns: list[dict[int, int]] = []
    for entry in basis:
        column: dict[int, int] = {}
        for slot, item in enumerate(entry):
            moved = vector_action(item, root, raising)
            if moved is None:
                continue
            target = list(entry)
            target[slot] = moved[0]
            row = index[tuple(sorted(target))]
            column[row] = column.get(row, 0) + moved[1]
        columns.append({row: value for row, value in sorted(column.items()) if value})
    return columns


def apply(columns: list[dict[int, int]], vector: dict[int, int]) -> dict[int, int]:
    out: dict[int, int] = {}
    for column, coefficient in vector.items():
        for row, value in columns[column].items():
            out[row] = out.get(row, 0) + coefficient * value
    return {row: value for row, value in out.items() if value}


def compose_word(
    actions: list[list[dict[int, int]]], word: tuple[int, ...], column: int
) -> dict[int, int]:
    vector = {column: 1}
    for action_index in reversed(word):
        vector = apply(actions[action_index], vector)
    return vector


def add_scaled(target: dict[int, int], source: dict[int, int], scale: int) -> None:
    for row, value in source.items():
        target[row] = target.get(row, 0) + scale * value
        if not target[row]:
            del target[row]


def coroot(weight: tuple[int, ...], root: int) -> int:
    if root < 4:
        return (weight[root] - weight[root + 1]) // 2
    return weight[4]


def total_weight(entry: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(sum(WEIGHTS[item][axis] for item in entry) for axis in range(ROOTS))


def metric() -> list[list[int]]:
    result = [[0] * VECTOR_DIMENSION for _ in range(VECTOR_DIMENSION)]
    for axis in range(ROOTS):
        result[2 * axis][2 * axis + 1] = (-1) ** axis
        result[2 * axis + 1][2 * axis] = (-1) ** axis
    result[10][10] = -2
    return result


def trace_columns(
    source: list[tuple[int, ...]], target: list[tuple[int, ...]], form: list[list[int]]
) -> list[dict[int, int]]:
    target_index = {entry: ordinal for ordinal, entry in enumerate(target)}
    columns: list[dict[int, int]] = []
    for entry in source:
        column: dict[int, int] = {}
        for left, right in combinations(range(4), 2):
            value = form[entry[left]][entry[right]]
            if not value:
                continue
            rest = tuple(entry[slot] for slot in range(4) if slot not in (left, right))
            row = target_index[rest]
            column[row] = column.get(row, 0) + value
        columns.append({row: value for row, value in sorted(column.items()) if value})
    return columns


def matrix_rank_mod(columns: list[dict[int, int]], rows: int, prime: int) -> int:
    dense = [[0] * len(columns) for _ in range(rows)]
    for column, values in enumerate(columns):
        for row, value in values.items():
            dense[row][column] = value % prime
    rank = 0
    for column in range(len(columns)):
        pivot = next((row for row in range(rank, rows) if dense[row][column]), None)
        if pivot is None:
            continue
        dense[rank], dense[pivot] = dense[pivot], dense[rank]
        inverse = pow(dense[rank][column], prime - 2, prime)
        dense[rank] = [(value * inverse) % prime for value in dense[rank]]
        for row in range(rows):
            if row == rank or not dense[row][column]:
                continue
            factor = dense[row][column]
            dense[row] = [
                (left - factor * right) % prime
                for left, right in zip(dense[row], dense[rank])
            ]
        rank += 1
        if rank == rows:
            break
    return rank


def encode_sparse(
    handle, columns: list[dict[int, int]], row_format: str
) -> tuple[int, int]:
    offsets = [0]
    rows: list[int] = []
    values: list[int] = []
    for column in columns:
        rows.extend(column)
        values.extend(column.values())
        offsets.append(len(rows))
    handle.write(struct.pack(f"<{len(offsets)}I", *offsets))
    handle.write(struct.pack(f"<{len(rows)}{row_format}", *rows))
    handle.write(struct.pack(f"<{len(values)}b", *values))
    return len(rows), max((abs(value) for value in values), default=0)


def main() -> None:
    assert sha256(REFERENCE) == REFERENCE_SHA256, "pinned vector convention drift"
    basis4 = list(combinations_with_replacement(range(VECTOR_DIMENSION), 4))
    basis2 = list(combinations_with_replacement(range(VECTOR_DIMENSION), 2))
    assert len(basis4) == 1001 and len(basis2) == 66

    actions4 = []
    actions2 = []
    for raising in (True, False):
        for root in range(ROOTS):
            actions4.append(symmetric_action(basis4, root, raising))
            actions2.append(symmetric_action(basis2, root, raising))

    form = metric()
    invariant_checks = 0
    for action in range(10):
        root = action % 5
        raising = action < 5
        for left in range(VECTOR_DIMENSION):
            moved_left = vector_action(left, root, raising)
            for right in range(VECTOR_DIMENSION):
                moved_right = vector_action(right, root, raising)
                residual = 0
                if moved_left:
                    residual += moved_left[1] * form[moved_left[0]][right]
                if moved_right:
                    residual += moved_right[1] * form[left][moved_right[0]]
                assert residual == 0
                invariant_checks += 1

    trace = trace_columns(basis4, basis2, form)
    trace_equivariance_checks = 0
    for action in range(10):
        for column in range(len(basis4)):
            left: dict[int, int] = {}
            for intermediate, coefficient in actions4[action][column].items():
                add_scaled(left, trace[intermediate], coefficient)
            right = apply(actions2[action], trace[column])
            assert left == right
            trace_equivariance_checks += 1

    commutator_checks = 0
    for i in range(ROOTS):
        for j in range(ROOTS):
            for column, entry in enumerate(basis4):
                residual: dict[int, int] = {}
                add_scaled(residual, compose_word(actions4, (i, 5 + j), column), 1)
                add_scaled(residual, compose_word(actions4, (5 + j, i), column), -1)
                if i == j:
                    expected = coroot(total_weight(entry), i)
                    if expected:
                        residual[column] = residual.get(column, 0) - expected
                        if not residual[column]:
                            del residual[column]
                assert not residual
                commutator_checks += 1

    cartan = [
        [2, -1, 0, 0, 0],
        [-1, 2, -1, 0, 0],
        [0, -1, 2, -1, 0],
        [0, 0, -1, 2, -1],
        [0, 0, 0, -2, 2],
    ]
    serre_checks = 0
    for offset in (0, 5):
        for i in range(ROOTS):
            for j in range(ROOTS):
                if i == j:
                    continue
                exponent = 1 - cartan[i][j]
                for column in range(len(basis4)):
                    residual: dict[int, int] = {}
                    # (ad X)^m Y = sum_k (-1)^k C(m,k) X^(m-k) Y X^k.
                    from math import comb

                    for k in range(exponent + 1):
                        word = (offset + i,) * (exponent - k) + (offset + j,) + (offset + i,) * k
                        add_scaled(residual, compose_word(actions4, word, column), (-1) ** k * comb(exponent, k))
                    assert not residual
                    serre_checks += 1

    ranks = {str(prime): matrix_rank_mod(trace, len(basis2), prime) for prime in (1000000007, 1000000009)}
    assert set(ranks.values()) == {66}

    OUT.mkdir(parents=True, exist_ok=True)
    payload = OUT / "source_action.bin"
    action_counts = []
    action_maxima = []
    with payload.open("wb") as handle:
        handle.write(b"HQ4ACT01")
        handle.write(struct.pack("<7I", 1, 11, 5, 1001, 66, 10, 0))
        for entry in basis4:
            handle.write(struct.pack("<4B", *entry))
        for entry in basis2:
            handle.write(struct.pack("<2B", *entry))
        handle.write(struct.pack("<121b", *(value for row in form for value in row)))
        for columns in actions4:
            count, maximum = encode_sparse(handle, columns, "H")
            action_counts.append(count)
            action_maxima.append(maximum)
        trace_count, trace_maximum = encode_sparse(handle, trace, "B")

    report = {
        "passed": True,
        "schema": "momentum-quartic-935-source-action-v1",
        "scope": "source Sym^4 action and harmonic trace only; no target or source-target join",
        "reference_path": str(REFERENCE.relative_to(ROOT)),
        "reference_sha256": REFERENCE_SHA256,
        "basis_order": "lexicographic nondecreasing tuples in vector order (+e1,-e1,...,+e5,-e5,0)",
        "source_raw_dimension": 1001,
        "trace_target_dimension": 66,
        "harmonic_kernel_dimension": 935,
        "chevalley_action_order": [f"{kind}{root + 1}" for kind in ("E", "F") for root in range(5)],
        "action_nnz": action_counts,
        "action_max_abs": action_maxima,
        "trace_nnz": trace_count,
        "trace_max_abs": trace_maximum,
        "trace_ranks_mod_prime": ranks,
        "vector_metric_nonzero": [[row, column, form[row][column]] for row in range(11) for column in range(11) if form[row][column]],
        "vector_metric_invariance_checks": invariant_checks,
        "trace_equivariance_checks": trace_equivariance_checks,
        "chevalley_commutator_checks": commutator_checks,
        "serre_checks": serre_checks,
        "payload_path": str(payload.relative_to(ROOT)),
        "payload_sha256": sha256(payload),
        "payload_bytes": payload.stat().st_size,
        "target_action_available": False,
        "corrected_source_D_transport_available": False,
        "source_target_joined": False,
    }
    (OUT / "report.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
