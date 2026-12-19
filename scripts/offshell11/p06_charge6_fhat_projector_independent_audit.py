#!/usr/bin/env python3
"""Independent all-PBW-cell audit of the charge-six Fhat projector."""

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
PBW = ROOT / "results/primitive_scalar_pbw_v2/device.json.bin"
PRIMARY = P06 / "actual-image-curvature-fourform-selector-charge6-fhat-projector.json"
OUT = P06 / "actual-image-curvature-fourform-selector-charge6-fhat-projector-independent-audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def charge(state):
    return sum((1 if i.bit_count() & 1 else -1) for i in range(16)
               if state >> i & 1)


def rank_mod(rows, prime):
    pivots = {}
    columns = len(rows)
    for column in range(columns):
        work = {row: rows[row].get(column, 0) % prime for row in range(columns)
                if rows[row].get(column, 0) % prime}
        while work:
            lead = min(work)
            old = pivots.get(lead)
            if old is None:
                inv = pow(work[lead], -1, prime)
                pivots[lead] = {r: value * inv % prime for r, value in work.items()}
                break
            factor = work[lead]
            work = {r: (work.get(r, 0) - factor * old.get(r, 0)) % prime
                    for r in set(work) | set(old)}
            work = {r: value for r, value in work.items() if value}
    return len(pivots)


def main():
    primary = json.loads(PRIMARY.read_text())
    assert primary["passed"] and primary["charge_six_dimension"] == 240
    assert sha(PBW) == primary["input_sha256"][str(PBW.relative_to(ROOT))]
    data = PBW.read_bytes()
    assert data[:8] == b"OMEGAPB1"
    states = struct.unpack_from("<65536I", data, 64)
    starts = struct.unpack_from("<65536I", data, 64 + 65536 * 4)
    sizes = struct.unpack_from("<65536I", data, 64 + 65536 * 8)
    offsets = struct.unpack_from("<65536I", data, 64 + 65536 * 12)
    cells = memoryview(data)[64 + 65536 * 20:64 + 65536 * 20 + 3140062 * 8].cast("q")
    assert len(set(states)) == 65536
    basis = [state for state in states if abs(charge(state)) == 6]
    assert len(basis) == 240 and basis == primary["charge_six_basis_states"]
    index = {state: i for i, state in enumerate(basis)}
    rows = [defaultdict(int) for _ in basis]
    nonzero_incoming = cross_incoming = inspected = 0
    for src_index, state in enumerate(states):
        start, size = starts[src_index], sizes[src_index]
        assert start <= src_index < start + size
        local_column = src_index - start
        for target_index in range(start, start + size):
            target = states[target_index]
            if target not in index:
                continue
            raw = cells[offsets[target_index] + local_column]
            assert raw % 256 == 0
            value = raw // 256 + (660 if src_index == target_index else 0)
            inspected += 1
            if not value:
                continue
            nonzero_incoming += 1
            if state not in index:
                cross_incoming += 1
            else:
                rows[index[target]][index[state]] += value
    rows = [dict(row) for row in rows]
    assert nonzero_incoming == 720 and cross_incoming == 0
    assert [[[j, value] for j, value in sorted(row.items())] for row in rows] == primary["fhat_sparse_matrix_rows"]
    trace = sum(rows[i].get(i, 0) for i in range(240))
    assert trace == 158400
    square_nonzero = 0
    for i, row in enumerate(rows):
        square = defaultdict(int)
        for middle, a in row.items():
            for j, b in rows[middle].items():
                square[j] += a * b
        assert {j: v for j, v in square.items() if v} == {j: 1320 * v for j, v in row.items()}
        square_nonzero += len(square)
    ranks = {str(p): rank_mod(rows, p) for p in (65521, 65537)}
    assert ranks == {"65521": 120, "65537": 120}
    chosen_rows = primary["pivot_output_state_indices"]
    chosen_columns = primary["pivot_input_state_indices"]
    assert len(chosen_rows) == len(chosen_columns) == 120
    assert [basis[i] for i in chosen_rows] == primary["pivot_output_fock_states"]
    assert [basis[i] for i in chosen_columns] == primary["pivot_input_fock_states"]
    minor = [{j: rows[i].get(k, 0) for j, k in enumerate(chosen_columns)
              if rows[i].get(k, 0)} for i in chosen_rows]
    minor_ranks = {str(p): rank_mod(minor, p) for p in (65521, 65537)}
    assert minor_ranks == {"65521": 120, "65537": 120}
    # Since x(x-1320) has distinct roots over Q, Fhat is diagonalizable.
    # Therefore rank = trace/1320, an exact upper and lower bound.
    assert trace // 1320 == 120
    mutation = [dict(row) for row in rows]
    mutation[0][0] = mutation[0].get(0, 0) + 1
    changed = sum(mutation[0].get(k, 0) * mutation[k].get(0, 0)
                  for k in mutation[0]) - 1320 * mutation[0][0]
    assert changed != 0
    report = {
        "schema": "p06-charge6-fhat-projector-independent-audit-v1",
        "passed": True,
        "primary_sha256": sha(PRIMARY),
        "pbw_sha256": sha(PBW),
        "basis_dimension": len(basis),
        "inspected_incoming_pbw_cells": inspected,
        "nonzero_incoming_edges": nonzero_incoming,
        "nonzero_cross_charge_incoming_edges": cross_incoming,
        "full_sparse_matrix_matches_primary": True,
        "exact_trace": trace,
        "exact_quadratic_identity": "Fhat^2=1320Fhat",
        "quadratic_checked_row_count": 240,
        "quadratic_nonzero_accumulator_keys": square_nonzero,
        "modular_ranks": ranks,
        "selected_120_coordinate_minor_ranks": minor_ranks,
        "exact_rank_by_squarefree_polynomial_and_trace": 120,
        "one_cell_mutation_quadratic_residual": changed,
        "scope": "Exact Fhat rank120 on the literal 240-state |charge|=6 unit-Fock subspace, and no incoming cross-charge matrix cells. This is a target-coordinate completeness certificate, not a source-map or correction-quotient rank.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
