#!/usr/bin/env python3
"""Ten-channel Spin(9)-scalar second-jet screen for the 320 constraint."""
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
from p06_selector_n1_128_right128_total768_highest import exact_kernel

OUT = ROOT / 'results/direct_splitting_fourform330_d1_20261031/null320_lowtype.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def z(value):
    a, b = int(round(value.real)), int(round(value.imag))
    if complex(a, b) != value:
        raise AssertionError('non-Gaussian coordinate')
    return a, b


def channel_sources(g, c, h):
    p, n = g[1], g[6]
    eye = np.eye(32, dtype=np.int64)
    result = [[] for _ in range(10)]
    for i, j in itertools.combinations(range(9), 2):
        H = h[i] @ h[j]
        forms = [((0, 1, 2 + i, 2 + j), -1)]
        for channel, matrix in enumerate((c @ p @ H, c @ n @ H,
                                          c @ (2 * p @ n - eye) @ H)):
            result[channel].append((forms, (-c) @ matrix @ c))
    for i, j, k in itertools.combinations(range(9), 3):
        H = h[i] @ h[j] @ h[k]
        pforms = [((0, 2 + i, 2 + j, 2 + k), 1),
                  ((1, 2 + i, 2 + j, 2 + k), 1)]
        nforms = [((0, 2 + i, 2 + j, 2 + k), 1),
                  ((1, 2 + i, 2 + j, 2 + k), -1)]
        for channel, matrix in enumerate((c @ p @ H, c @ n @ H, c @ H)):
            result[3 + channel].append((pforms, (-c) @ matrix @ c))
            result[6 + channel].append((nforms, (-c) @ matrix @ c))
    for indices in itertools.combinations(range(9), 4):
        H = eye.copy()
        for i in indices:
            H = H @ h[i]
        result[9].append(([((2 + indices[0], 2 + indices[1],
                             2 + indices[2], 2 + indices[3]), 2)],
                          (-c) @ (c @ H) @ c))
    if [len(x) for x in result] != [36,36,36,84,84,84,84,84,84,126]:
        raise AssertionError('ten channel inventory')
    return result


def main():
    g, c, h = scalar.frame()
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    channels = channel_sources(g, c, h)
    residuals = []
    lvalues = []
    supports = []
    for channel in channels:
        u = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        lvalue = 0j
        for forms, J in channel:
            if not np.array_equal(J.T, -J):
                raise AssertionError('second jet skewness')
            for ext, coefficient in forms:
                B, U = jet.matrices(gamma, c, metric, ext)
                lvalue += coefficient * sum(B[a,b] * J[a,b]
                                            for a in range(32) for b in range(a+1,32))
                for a in ext:
                    u[a] += coefficient * U[a] @ J
        projected, _ = jet.project(u, dual_gamma, metric)
        residuals.append({(a,row,col): z(projected[a][row,col])
                          for a in range(11) for row in range(32) for col in range(32)
                          if projected[a][row,col]})
        lvalues.append(z(lvalue))
        supports.append(sum(int(np.count_nonzero(x)) for x in projected))
    rows = defaultdict(dict)
    for column, values in enumerate(residuals):
        for key, pair in values.items():
            for component, value in enumerate(pair):
                if value:
                    rows[(key,component)][column] = value
    rank, kernel = exact_kernel(rows, 10)
    for vector in kernel:
        if any(sum(row.get(j,0)*vector[j] for j in range(10)) for row in rows.values()):
            raise AssertionError('exact kernel residual')
    kernel_lvalues = [[sum(vector[j]*lvalues[j][component] for j in range(10))
                       for component in (0,1)] for vector in kernel]
    report = {
        'schema': 'direct-splitting-fourform330-d1-null320-lowtype-v1',
        'passed': True,
        'channels': ['36 active-active','36 radical-radical','36 mixed',
                     '84p active-active','84p radical-radical','84p mixed',
                     '84n active-active','84n radical-radical','84n mixed',
                     '126 mixed'],
        'residual_support': supports,
        'exact_rank': rank, 'kernel_dimension': len(kernel),
        'kernel_basis': kernel,
        'L330_values': [list(x) for x in lvalues],
        'kernel_L330_values': kernel_lvalues,
        'coordinate_rows': len(rows),
        'normalization': 'external null polarizations scaled by 2 to integral orthonormal E basis, derivative-bivector jets raised with C^-1, 4U convention',
        'boundary': 'Ten Spin9-scalar second-D-jet channels at p=0, projected 320 first-derivative theta-linear equation only. The p-linear theta-cubic obstruction, higher theta corrections, actual C_sigma, generic-null Fhat and physical head remain open.',
        'bindings': {str(path.relative_to(ROOT)): sha(path)
                     for path in (cd.GAMMA, cd.SCREEN, jet.OUT)},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'rank':rank,'kernel_dimension':len(kernel),
                      'kernel_L330_values':kernel_lvalues}))


if __name__ == '__main__':
    main()
