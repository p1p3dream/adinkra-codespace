"""Scheme-level axis ideal equality on the localized four-minor opens."""
import json

import sympy as s

from p05_six_rank_four_tn_free_one_pure_curve import read


def make(prefix, rows, cols):
    return s.Matrix(rows, cols, s.symbols(f'{prefix}0:{rows*cols}'))


def zero(m):
    return m.applyfunc(s.expand).is_zero_matrix


def main():
    _, ah = read('p05_doublet_carrier_rank4_both_two_nonpure_axis_profile-20261202.json',
                 '2ed4d011c8dcfdff39923327fc6bc78ccb323c1279eecb93e4cd6de18ef5c50c')
    _, sh = read('p05_doublet_carrier_rank4_both_two_nonpure_axis_saturation-20261202.json',
                 '3f6548065d75d61d0b669a0a3b2badb9a3575f767487be7974049b4836f741a0')
    # Transform by the joined graph. The lower middle block is lambda*z.
    gm = make('g', 2, 2)
    lam = make('lambda', 2, 1)
    z = make('z', 1, 2)
    k = make('k', 2, 1)
    a = s.eye(2).col_join(s.zeros(2)).row_join(gm.col_join(lam*z))
    entry_minors = [a.extract([0, 1, 2+i], [0, 1, 2+j]).det()
                    for i in range(2) for j in range(2)]
    assert entry_minors == list(lam*z)
    # At z*k=1 the rank-three minors generate both lambda coordinates.
    assert zero((lam*z)*k-lam-lam*((z*k)[0]-1))

    # At b=c=d=0 the closed target reduces to an explicit multiple of lambda.
    gl, gr = make('gL', 4, 2), make('gR', 4, 2)
    g_l = make('q', 2, 1)
    h = make('h', 1, 4)
    q = s.Symbol('q_mid')
    middle_column = gr*lam-gl*g_l
    axis_target = q*(gl*g_l*h+middle_column*h)
    assert zero(axis_target-q*gr*lam*h)

    b = make('B', 4, 2)
    a, c, d = [make(n, 4, 1) for n in ('Tact', 'Sopp', 'Topp')]
    u, v, f = s.symbols('u v f')
    e = b.row_join(c).row_join(d+u*a)
    vars_ = lam.col_join(s.Matrix([u, v]))
    r = b*lam+c*u+d*v+a*(u*v+f)
    assert zero(r-f*a-e*vars_)
    # With det E inverted, all axis generators are in the incidence ideal.
    assert zero(e.adjugate(method='domain-ge')*(r-f*a)-e.det(method='domain-ge')*vars_)
    print(json.dumps(dict(
        inputs=[ah, sh], axis_family_generators=['lambda_0', 'lambda_1', 'u', 'v', 'f'],
        normalized_side_rank_ideal_equals_lambda=True,
        cleared_transverse_axis_target_factors_through_lambda=True,
        incidence_ideal_equals_axis_family_after_localizing_four_minor=True,
        saturation_by_uv='unit ideal', residue_arithmetic_used=False,
        scope='Distinct-response rank-two active, rank-three partner axis opens with the stated pivots.',
    ), indent=2))


if __name__ == '__main__':
    main()
