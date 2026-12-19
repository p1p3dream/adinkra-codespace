#!/usr/bin/env python3
"""Exact 120-dimensional Fhat image on the selector charge-six Fock sector."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import p06_grade24_h3_f1_probe as fock

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
OUT = P06 / 'actual-image-curvature-fourform-selector-charge6-fhat-projector.json'
MODULUS = 65521


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def modular_pivots(matrix: list[list[int]]) -> tuple[list[int], list[int]]:
    rows = []
    columns = []
    echelon = {}
    for index, source in enumerate(matrix):
        row = [value % MODULUS for value in source]
        while True:
            column = next((j for j, value in enumerate(row) if value), None)
            if column is None:
                break
            if column not in echelon:
                inverse = pow(row[column], -1, MODULUS)
                echelon[column] = [value * inverse % MODULUS for value in row]
                rows.append(index)
                columns.append(column)
                break
            factor = row[column]
            pivot = echelon[column]
            row = [(value - factor * other) % MODULUS
                   for value, other in zip(row, pivot)]
    return rows, columns


def main() -> None:
    states, starts, sizes, offsets, numerator = fock.load_pbw()
    charge_six = [state for state in states if abs(fock.charge(state)) == 6]
    assert len(charge_six) == 240
    index = {state: position for position, state in enumerate(charge_six)}
    matrix = [[0] * 240 for _ in range(240)]
    incoming_edges = 0
    cross_charge_nonzero = 0
    for row_index, middle in enumerate(states):
        for j in range(sizes[row_index]):
            column_index = starts[row_index] + j
            output = states[column_index]
            if output not in index:
                continue
            raw = numerator[offsets[row_index] + j]
            assert raw % 256 == 0
            value = raw // 256 + (660 if row_index == column_index else 0)
            if not value:
                continue
            incoming_edges += 1
            if middle not in index:
                cross_charge_nonzero += 1
            else:
                matrix[index[output]][index[middle]] = value
    assert incoming_edges == 720 and cross_charge_nonzero == 0
    assert sum(bool(value) for row in matrix for value in row) == 720
    assert sum(matrix[i][i] for i in range(240)) == 158400
    product = [[0] * 240 for _ in range(240)]
    for i, row in enumerate(matrix):
        for k, value in enumerate(row):
            if not value:
                continue
            for j, other in enumerate(matrix[k]):
                if other:
                    product[i][j] += value * other
    assert all(product[i][j] == 1320 * matrix[i][j]
               for i in range(240) for j in range(240))
    rows, columns = modular_pivots(matrix)
    assert len(rows) == len(columns) == 120
    mutated = [row[:] for row in matrix]
    mutated[0][0] += 1
    assert sum(mutated[i][i] for i in range(240)) != 158400
    assert sum(mutated[0][k] * mutated[k][0] for k in range(240)) != 1320 * mutated[0][0]
    report = {
        'schema': 'p06-selector-charge6-fhat-projector-v1',
        'passed': True,
        'charge_six_basis_states': charge_six,
        'charge_six_dimension': 240,
        'nonzero_incoming_edges': incoming_edges,
        'nonzero_cross_charge_incoming_edges': cross_charge_nonzero,
        'fhat_sparse_matrix_rows': [
            [[j, value] for j, value in enumerate(row) if value]
            for row in matrix
        ],
        'exact_quadratic_identity': 'Fhat_charge6^2=1320*Fhat_charge6',
        'exact_trace': 158400,
        'exact_rank_from_quadratic_identity_and_trace': 120,
        'modular_rank': 120,
        'modulus': MODULUS,
        'pivot_output_state_indices': rows,
        'pivot_input_state_indices': columns,
        'pivot_output_fock_states': [charge_six[i] for i in rows],
        'pivot_input_fock_states': [charge_six[i] for i in columns],
        'one_cell_mutation_detected': True,
        'input_sha256': {str(fock.PBW.relative_to(ROOT)): sha(fock.PBW)},
        'scope': 'Exact charge-six Fhat projector factor for selector targets. Fhat has rank120 on the 240-dimensional |charge|=6 Fock sector, with no incoming cross-charge matrix cells. Any Fhat target in this sector is determined by the 120 selected output coordinates on every input state. This is not a target-map rank, correction quotient or selector verdict.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
