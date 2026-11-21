#!/usr/bin/env python3
"""Exact p-linear theta-cubic defects of the two 320-closed theta² sources."""
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_null_lowtype as low
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

OUT = ROOT / 'results/direct_splitting_fourform330_d1_20261031/p_lift320.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sign(values):
    if len(set(values)) != len(values):
        return 0
    return -1 if sum(values[i] > values[j] for i in range(len(values))
                     for j in range(i + 1, len(values))) & 1 else 1


def source_matrices(channels, coefficients):
    source = defaultdict(lambda: np.zeros((32, 32), dtype=complex))
    for channel_coefficient, channel in zip(coefficients, channels):
        if not channel_coefficient:
            continue
        for forms, jet_matrix in channel:
            for ext, external_coefficient in forms:
                source[ext] += channel_coefficient * external_coefficient * jet_matrix
    return {key: value for key, value in source.items() if np.any(value)}


def defect(source, gamma, c, metric, dual_gamma, momentum):
    out = defaultdict(complex)
    derivative = {beta: [(rho, momentum[beta, rho]) for rho in range(32)
                         if momentum[beta, rho]] for beta in range(32)}
    for ext, J in source.items():
        _, u = jet.matrices(gamma, c, metric, ext)
        for a in ext:
            matrix = u[a]
            for alpha in range(32):
                for beta in range(32):
                    coefficient = matrix[alpha, beta]
                    if not coefficient:
                        continue
                    for rho, pvalue in derivative[beta]:
                        for left in range(32):
                            for right in range(left + 1, 32):
                                value = J[left, right]
                                orientation = sign((rho, left, right))
                                if value and orientation:
                                    triple = tuple(sorted((rho, left, right)))
                                    out[(a, alpha, triple)] += coefficient * pvalue * value * orientation
    out = {key: value for key, value in out.items() if value}
    triples = sorted({key[2] for key in out})
    projected = {}
    for triple in triples:
        vector = [np.array([out.get((a, alpha, triple), 0)
                            for alpha in range(32)], dtype=complex) for a in range(11)]
        trace = sum((metric[a] * dual_gamma[a] @ vector[a] for a in range(11)),
                    np.zeros(32, dtype=complex))
        for a in range(11):
            values = 11 * vector[a] - dual_gamma[a] @ trace
            for alpha, value in enumerate(values):
                if value:
                    projected[(a, alpha, triple)] = low.z(value)
    return len(out), projected


def main():
    low_receipt = json.loads(low.OUT.read_text())
    if low_receipt['kernel_dimension'] != 2:
        raise AssertionError('theta² kernel input drift')
    g, c, h = scalar.frame()
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    channels = low.channel_sources(g, c, h)
    momentum = c @ g[1]
    outputs = []
    raw_support = []
    for coefficients in low_receipt['kernel_basis']:
        source = source_matrices(channels, coefficients)
        raw, projected = defect(source, gamma, c, metric, dual_gamma, momentum)
        raw_support.append(raw)
        outputs.append(projected)
    rank = 0
    witness = None
    all_keys = sorted(set(outputs[0]) | set(outputs[1]))
    for key in all_keys:
        x, y = outputs[0].get(key, (0,0)), outputs[1].get(key, (0,0))
        if x != (0,0) or y != (0,0):
            rank = 1
            for other in all_keys:
                u, v = outputs[0].get(other, (0,0)), outputs[1].get(other, (0,0))
                determinant = x[0]*v[0]-y[0]*u[0]
                if determinant:
                    rank = 2
                    witness = [list(key[0:2])+[list(key[2])],
                               list(other[0:2])+[list(other[2])],determinant]
                    break
            break
    report = {
        'schema': 'direct-splitting-fourform330-d1-320-p-lift-v1',
        'passed': True, 'momentum': 'p=v1, G_D=C Gamma_v1',
        'theta²_kernel_basis': low_receipt['kernel_basis'],
        'raw_theta³_support': raw_support,
        'projected_theta³_support': [len(x) for x in outputs],
        'projected_defect_rank_lower_bound': rank,
        'exact_rank2_witness_if_found': witness,
        'boundary': 'Only the p-linear theta³ defects of the two theta² kernel seeds. Nonzero defects mean the uncorrected quadratic superfields fail at generic null momentum. A theta4 source may cancel them; no obstruction class or generic-null no-go is claimed.',
        'bindings': {str(path.relative_to(ROOT)): sha(path)
                     for path in (low.OUT, cd.GAMMA, cd.SCREEN)},
    }
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'raw':raw_support,'projected':report['projected_theta³_support'],
                      'rank_lower_bound':rank,'witness':witness}))


if __name__ == '__main__':
    main()
