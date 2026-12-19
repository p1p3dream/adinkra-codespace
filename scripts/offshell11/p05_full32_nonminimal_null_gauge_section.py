#!/usr/bin/env python3
"""Bind the lower-exactness premise and a literal nonclosed bare-section defect."""
from hashlib import sha256
import json
from pathlib import Path

import p05_full32_cartan_offline_spin_overlap as O


def check(path, expected):
    actual = sha256(path.read_bytes()).hexdigest()
    assert actual == expected
    return actual


def main():
    root = Path(__file__).resolve().parents[2]
    docs = root / 'docs/11d-offshell-work/P05'
    premise = {
        'ordinary_parameter_exactness_and_minimal_comparison': check(
            docs / 'p05_full32_pure_spinor_full_first_normal_transport-20261203.md',
            '2a18b2d0dd5771b02d62470e35f278c82b29e764ed1d3318e62aea8943ebf94d'),
        'polynomial_resolution_binding': check(
            root / 'results/pure_spinor_explicit_resolution_v1/report.json',
            'ab348218138d9817bc7a35a4d2b41ae5172853f8cc5567d389e57205d612c5cc'),
        'regulator_corrected_rigid_operators': check(
            docs / 'p05_full32_nonminimal_regulated_rigid_ward-20261203.md',
            'b00cb6edb26d9188dcba339592f3500641b4d07da4219bf60a3272633cbbe8bc'),
    }

    C = {(i,31-i): O.F(O.cl.gram.C[i]) for i in range(32)}
    vector = O.table(1)
    null_bilinear = O.mul(C,vector[(1,)])
    assert null_bilinear and all(i >= 16 and j >= 16 for i,j in null_bilinear)
    v = (0,7)
    eval_quad = lambda g: sum(O.mul(C,g).get((i,j),0) for i in v for j in v)
    squares = [eval_quad(g) for _,g in sorted(vector.items())]
    assert len(squares)==11 and not any(squares)
    bivector = eval_quad(O.table(2)[(6,7)])
    assert bivector==8
    assert O.cl.pc.metric_signs()[0]==1

    print(json.dumps({
        'schema':'p05-full32-nonminimal-null-gauge-section-v1',
        'bound_premises':premise,
        'radical_smooth_line_coefficients':[[0,1],[7,1]],
        'vector_quadratic_values':list(map(str,squares)),
        'bivector_6_7_value':str(bivector),
        'pinned_null_bilinear_support_only_active':True,
        'bare_input':'X=lambda_0^3 theta^0',
        'restricted_d_X':'t^4',
        'defect':'(r_0/2) X',
        'restricted_Q_defect':{'coefficient':'-1/2','monomial':'t^4 dbar_t'},
        'module_scope':'all 32 charges at fixed nonzero null momentum; projective lifting proof in note; no Lorentz or coordinate-linear section asserted',
    },indent=2))


if __name__ == '__main__':
    main()
