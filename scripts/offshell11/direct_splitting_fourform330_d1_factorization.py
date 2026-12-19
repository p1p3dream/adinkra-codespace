#!/usr/bin/env python3
"""Exact Γ4D divergence identity and a wrong-symmetry mutation control."""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
from vector_grade14_weyl_reduction import pairing

OUT = ROOT / 'results/direct_splitting_fourform330_d1_20261031/factorization.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def transport(matrix, t):
    out = np.zeros((32, 32), dtype=complex)
    for a in range(32):
        aa, sa = t[a]
        for b in range(32):
            bb, sb = t[b]
            out[aa, bb] += sa * sb * matrix[a, b]
    return out


def scalar_contraction(matrix):
    coefficients = {0: 0j, 1: 0j}
    for a in range(32):
        for b in range(32):
            value, degree = pairing(a, b)
            if value:
                coefficients[degree] += matrix[a, b] * value
    return coefficients


def main():
    t = cd.charge_dual()
    g, c, h = scalar.frame()
    p, n = g[1], g[6]
    forms = {
        '36_pnH2': c @ (2 * p @ n - np.eye(32, dtype=np.int64)) @ h[0] @ h[1],
        '84_pH3': c @ p @ h[0] @ h[1] @ h[2],
        '84_nH3': c @ n @ h[0] @ h[1] @ h[2],
        '126_H4': c @ h[0] @ h[1] @ h[2] @ h[3],
    }
    counts = {}
    for name, old in forms.items():
        matrix = transport(old, t)
        if not np.array_equal(matrix.T, -matrix):
            raise AssertionError(f'B=C Gamma4 not skew {name}')
        contraction = scalar_contraction(matrix)
        if contraction != {0: 0j, 1: 0j}:
            raise AssertionError(f'skew B symmetric Clifford contraction {name}')
        checked = 0
        for a in range(32):
            for b in range(a + 1, 32):
                # L uses B_ab W(D_a wedge D_b), with
                # W_ab=D_a D_b-g_ab. The ordered D-divergence has
                # coefficient B_ab-B_ba=2 B_ab and symmetric terms zero.
                if matrix[a, b] - matrix[b, a] != 2 * matrix[a, b]:
                    raise AssertionError(f'ordered divergence coefficient {name,a,b}')
                checked += 1
        counts[name] = {'skew_entries_checked': 1024,
                        'ordered_pairs_checked': checked,
                        'scalar_contraction_by_s_degree': {'0': [0, 0], '1': [0, 0]}}
    wrong = np.zeros((32, 32), dtype=complex)
    wrong[16, 31] = wrong[31, 16] = 1
    mutation = scalar_contraction(wrong)
    if mutation[0] == 0:
        raise AssertionError('symmetric coefficient mutation undetected')
    report = {
        'schema': 'direct-splitting-fourform330-d1-factorization-v1',
        'passed': True,
        'identity': 'sum_alpha D_alpha T_alpha(A)=2 L330(A), T_alpha(A)=sum_beta B_alpha_beta D_beta A, B=C Gamma4 and L330=sum_alpha<beta B_alpha_beta W(D_alpha wedge D_beta) A',
        'proof': 'B is skew, the Clifford pairing g_alpha_beta is symmetric, and W_ab=D_a D_b-g_ab. Pairing the alpha,beta and beta,alpha ordered terms gives B_ab(D_aD_b-D_bD_a)=2 B_ab W_ab. The identity is polynomial in momentum and holds before either old source constraint or Fhat.',
        'null_branch_canaries': counts,
        'wrong_symmetric_coefficient_mutation_scalar': [int(mutation[0].real), int(mutation[0].imag)],
        'consequence': 'ker T is contained in ker L330, hence Fhat L330(ker T intersect external330 tensor C_sigma)=0 over the full polynomial ring and every fiber.',
        'bindings': {str(path.relative_to(ROOT)): sha(path)
                     for path in (cd.GAMMA, cd.SCREEN)},
        'boundary': 'Only this exact spinor32 first-D constraint tied to B=C Gamma4. Other 320/1408/3520/5280 projections, coupled parent constraints, and altered L operators are not excluded.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'identity': report['identity']}))


if __name__ == '__main__':
    main()
