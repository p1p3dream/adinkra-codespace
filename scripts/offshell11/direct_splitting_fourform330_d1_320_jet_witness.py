#!/usr/bin/env python3
"""Exact nonzero second-jet witness in the 320 first-D symbol kernel."""
import hashlib
import itertools
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

OUT = ROOT / 'results/direct_splitting_fourform330_d1_20261031/jet320.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def matrices(gamma, c, metric, ext):
    four = c.copy()
    for a in ext:
        four = four @ gamma[a]
    u = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
    for position, a in enumerate(ext):
        triple = c.copy()
        for b in ext[:position] + ext[position + 1:]:
            triple = triple @ gamma[b]
        u[a] = metric[a] * (-1 if position & 1 else 1) * triple
    return four, u


def project(u, dual_gamma, metric):
    zero = np.zeros((32, 32), dtype=complex)
    trace = sum((metric[a] * dual_gamma[a] @ u[a] for a in range(11)), zero.copy())
    return [11 * u[a] - dual_gamma[a] @ trace for a in range(11)], trace


def main():
    g, c, h = scalar.frame()
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    u = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
    fourform_count = 0
    second_jet_nonzero = 0
    lvalue = 0j
    mutant = None
    for ext in itertools.combinations(range(11), 4):
        four, gamma3 = matrices(gamma, c, metric, ext)
        # Raise both antisymmetric spinor slots and all four vector slots.
        jet = np.prod([metric[a] for a in ext]) * (-c) @ four @ c
        if not np.array_equal(jet.T, -jet):
            raise AssertionError(f'second jet not antisymmetric {ext}')
        second_jet_nonzero += int(np.count_nonzero(jet))
        lvalue += sum(four[a, b] * jet[a, b]
                      for a in range(32) for b in range(a + 1, 32))
        for a in ext:
            u[a] += gamma3[a] @ jet
        if mutant is None:
            entries = np.argwhere(jet != 0)
            row, col = map(int, entries[0])
            if row > col:
                row, col = col, row
            changed = np.zeros((32, 32), dtype=complex)
            changed[row, col] = 1
            changed[col, row] = -1
            mutant = [gamma3[a] @ changed for a in range(11)]
        fourform_count += 1
    projected, trace = project(u, dual_gamma, metric)
    if any(np.any(x) for x in projected):
        raise AssertionError('320 second-jet residual')
    if lvalue != 5280:
        raise AssertionError(f'nonzero L330 calibration {lvalue}')
    mutated_projected, _ = project(mutant, dual_gamma, metric)
    mutation = sum(int(np.count_nonzero(x)) for x in mutated_projected)
    if mutation == 0:
        raise AssertionError('single jet-cell mutation undetected')
    report = {
        'schema': 'direct-splitting-fourform330-d1-320-jet-v1',
        'passed': True, 'fourform_basis_count': fourform_count,
        'second_jet_nonzero_cells': second_jet_nonzero,
        'second_jet': 'J_E=eta_E C^-1 (C Gamma_E) C^-T, skew in derivative labels',
        'projected_320_residual_nonzero_cells': 0,
        'L330_second_jet_value': int(lvalue.real),
        'gamma_trace_nonzero_cells': sum(int(np.count_nonzero(x)) for x in [trace]),
        'jet_cell_mutation_projected_nonzero_cells': mutation,
        'interpretation': 'At zero momentum, the quadratic theta superfield with second jet J is an exact polynomial solution of P320(U)=0 and has nonzero L330. This proves the 320 constraint does not factor L330 at the first prolongation symbol.',
        'boundary': 'Zero-momentum/second-jet witness only. A polynomial or O-integral generic-null solution, actual C_sigma membership, Fhat scalar unit and physical head are not established.',
        'bindings': {str(path.relative_to(ROOT)): sha(path)
                     for path in (cd.GAMMA, cd.SCREEN)},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'L330': int(lvalue.real), 'mutation': mutation}))


if __name__ == '__main__':
    main()
