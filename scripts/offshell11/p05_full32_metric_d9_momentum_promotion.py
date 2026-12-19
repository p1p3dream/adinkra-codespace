#!/usr/bin/env python3
"""Bind the fixed theta-nine promotion and check a literal top-kernel column."""
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path

import numpy as np

import p05_full32_metric_theta_nine_source_row as W


ROOT = Path(__file__).resolve().parents[2]
DIR = ROOT / 'docs/11d-offshell-work/P05'
CHAIN = 'docs/adynkra-11d-finite-koszul-comparison-20260913.md'
INPUTS = {
    'd9_hook_stream_complete': '8633f9045530f9aad45dccc4d82647512a3b30c55e2a16ddf7df10e1cc97469b',
    'theta_nine_block': 'bd2bb11f28df75c76993549d6fcb24acbde9a19525a0ded91dcaef0f3de3833f',
    'theta_nine_source_row': 'f1cf7336c94e537c9352f1a584577008da9bb3d9c2e4de31fe87c5db4c3821f8',
    'c10_theta_factor': 'c2a668ea485ac1f03af3502e751e874dbaa225a567e027389b5dd0bdfb7e5bda',
    'b8_curvature_pilot': '025765a701465c7788e5614fdd1995b46adba29f4caf5a030bff96d9bab87622',
    'closed_source': '6f931acbb98a6a99d8dfe4a46eea11722f8bbeb7d2c22860c4b373f2522e3d6f',
}


def read_bound():
    receipts = {}
    for name, sha in INPUTS.items():
        path = DIR / f'p05_full32_metric_{name}-20261203.json'
        assert W.digest(path) == sha
        receipts[name] = json.loads(path.read_bytes())
    block = receipts['theta_nine_block']
    assert W.digest(ROOT / CHAIN) == block['bound_archives'][CHAIN]
    assert block['pinned_derivative_slots'] == ['1/2', '-1/2']
    for row in block['closure_coefficients']:
        assert all(Fraction(x) + Fraction(y) == 0
                   for x, y in zip(row['q0_y8'], row['M_k_y6']))
    assert sum(any(Fraction(x) for x in row['q0_y8'])
               for row in block['closure_coefficients']) == 2
    stream = receipts['d9_hook_stream_complete']
    assert stream['untested_orbits'] == stream['untested_literal_rows'] == 0
    assert len(stream['active_indices']) == 15 and stream['matched_orbits'] == 744
    top = receipts['b8_curvature_pilot']
    assert top['genuine_only_full_chart_surjectivity'] and top['natural_row_order_minor'] == 8949
    return block


def mask_quotient(form):
    """Substitute theta18 = i theta16, i.e. take the quotient by m."""
    bit16, bit18 = 1 << 16, 1 << 18
    out = {}
    for mask, c in form.items():
        if mask & bit18:
            if mask & bit16:
                continue
            c = W.sm(-1 if mask & (1 << 17) else 1, W.mul(c, W.II))
            mask = (mask ^ bit18) | bit16
        W.push(out, mask, c)
    return out


def main():
    block = read_bound()
    archive = W.S.A
    fol = 'h_spinor_1760_physical_join_v1'
    binary = 'device_report.json.basis.bin'
    G = archive.load(fol, 16392, (11, 32, 32), 'i1', b'H1760MJ1', binary).astype(np.int64)
    C = archive.load(fol, 16392 + 11264, (32, 32), 'i1', b'H1760MJ1', binary).astype(np.int64)
    assert np.array_equal(C.T, -C)
    a = {16: W.ONE, 18: W.II}
    eta = {18: W.neg(W.II)}
    rad = (1 << 16) - 1

    def polar(matrix, spectator=False):
        if spectator:
            return W.lin([W.one(t) for t in matrix[20]])
        return W.lin([(int(matrix[16, j]), int(matrix[18, j])) for j in range(32)])

    def p6(form):
        return {mask: c for mask, c in form.items() if (mask & rad).bit_count() == 6}

    theta = polar(C, spectator=True)
    m = {1 << 16: W.ONE, 1 << 18: W.II}
    n = {1 << 16: W.ONE}
    assert theta == {1 << 5: W.ONE}
    assert polar(C @ (G[0] - G[1])) == {mask: W.sm(2, c) for mask, c in m.items()}
    assert all(W.interior(a, x) == {} for x in (theta, m))
    assert W.interior(a, n) == W.interior(eta, m) == {0: W.ONE}
    assert W.interior(eta, n) == {} and mask_quotient(m) == {}
    # The numerical spinor satisfies all equations of the ordinary cone.
    for g in G:
        form = C @ g
        assert (int(form[16, 16] - form[18, 18]), int(form[16, 18] + form[18, 16])) == W.ZERO

    # Q9 is the upstairs lambda derivative along v of K^3 (R_i R_j S^ij).
    # Evaluate the entire differentiated sum, including the time-index sign.
    U = {}
    for i, j in combinations(range(11), 2):
        factors = (C @ G[i], C @ G[j], C @ G[i] @ G[j])
        for slot in range(3):
            u, v, w = (polar(f, spectator=(k == slot)) for k, f in enumerate(factors))
            for mask, c in W.wedge(W.wedge(u, v), w).items():
                assert i >= 2 or mask & rad != mask
                W.push(U, mask, W.sm(-1 if i == 0 else 1, c))
    U_3r = {mask: c for mask, c in U.items() if mask & rad == mask}
    K = {W.mask((i, j)): W.one(C[i, j])
         for i, j in combinations(range(32), 2) if C[i, j]}
    assert all((mask & rad).bit_count() == 1 for mask in K)
    A = W.interior(a, K)
    assert A and all(mask & rad == mask for mask in A)
    K2 = W.wedge(K, K)
    Q9 = W.wedge(W.wedge(K2, K), U)
    B8 = W.interior(a, Q9)
    b6 = p6(B8)
    assert b6 == {mask: W.sm(3, c)
                  for mask, c in W.wedge(K2, W.wedge(A, U_3r)).items()}
    assert not W.interior(a, B8) and not W.interior(a, b6)
    assert len(U_3r) == 44 and len(b6) == 5016
    assert sum(not (mask & W.mask((5, 16, 18))) for mask in b6) == 3000

    beta = (0, 1, 2, 4, 6, 7, 17, 19)
    key = W.mask(beta)
    mb = W.wedge(m, b6)
    b6_class = mask_quotient(b6)
    assert mask_quotient(W.interior(eta, mb)) == b6_class
    assert W.wedge(m, b6_class) == mb
    assert b6_class[key] == (-18, 0) and not key & W.mask((5, 16, 18))
    raw = W.neg(mb[key | (1 << 16)])
    assert raw == (18, 0) and W.neg(mb[key | (1 << 18)]) == (0, -18)
    assert W.P == 65521 and (8949 * b6_class[key][0]) % W.P == 35481
    print(json.dumps({
        'schema': 'p05-fixed-d9-momentum-promotion-v1',
        'scope': 'fixed a,v, six radical theta labels and theta nine only',
        'bound_receipts': INPUTS,
        'finite_chain_map_sha256': block['bound_archives'][CHAIN],
        'gamma_C_sha256': block['bound_archives'][f'{fol}/{binary}'],
        'closure_sign_controls_from_archive': block['closure_coefficients'],
        'pre_momentum_defect': 'E=P6(i_a C10+Theta y8)',
        'literal_contracted_defect': 'i_a E=m wedge P6(Theta y6)',
        'promotion': 'E=0 modulo (m) from E=0 modulo (m,n) and i_a E=0 modulo (m)',
        'required_B8_class': '[P6 B8]_m=[i_eta E]_m, eta=-i interior_18; M_k=-m wedge',
        'global_top_kernel': 'q0 partial_{lambda,v} (K^3 sum_{i<j} R_i wedge R_j wedge S^ij)',
        'pinned_top_kernel_actual_q0_zero': True,
        'U_3rad_exact_terms': len(U_3r),
        'P6_B8_exact_terms': len(b6),
        'P6_B8_without_5_16_18_terms': 3000,
        'quotient_word': beta,
        'required_quotient_word': [0, 0],
        'kernel_quotient_word_gaussian': b6_class[key],
        'actual_M_k_kernel_insert_16_gaussian': raw,
        'actual_M_k_kernel_insert_18_gaussian': [0, -18],
        'prime': W.P,
        'joint_43_row_minor_in_quotient_normalization': 35481,
        'joint_43_row_minor_in_insert_16_normalization': (8949 * raw[0]) % W.P,
        'remaining_momentum_rows_solved': False,
        'source_or_top_columns_recomputed': False,
    }, sort_keys=True, indent=2))


if __name__ == '__main__':
    main()
