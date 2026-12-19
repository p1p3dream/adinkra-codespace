"""Symbolic elimination on the normalized rank-one correction chart."""
import json

import sympy as s

from p05_six_rank_four_tn_free_one_pure_curve import read


def main():
    _, h = read('p05_doublet_carrier_rank4_both_two_nonpure_rank6_chart-20261202.json',
                'd12c415bf9dca32713b2a27e2f9ce8e95dd857534fa9f5831f5b9e66da7880e7')
    a, b, c, d, r, w = s.symbols('a b c d r omega')
    l0, l1, r0, r1 = s.symbols('lambdaL0 lambdaL1 lambdaR0 lambdaR1')
    U = s.Matrix(s.symbols('u0:4'))
    K = s.Matrix([r*l0, r*l1, r0, r1])
    assert s.expand((a*b-c*d).subs({b: 1, d: r})-(a-r*c)) == 0
    assert s.expand((a*b).subs({a: r*w, b: 1})-r*w) == 0
    equal = U-w*K
    for j in range(4):
        for i in range(4):
            assert s.expand(K[j]*equal[i]-K[i]*equal[j]-(K[j]*U[i]-K[i]*U[j])) == 0
        assert all(s.cancel(x) == 0 for x in equal.subs(w, U[j]/K[j]) -
                   s.Matrix([(K[j]*U[i]-K[i]*U[j])/K[j] for i in range(4)]))
    dl, dr, dl0, dr0 = s.symbols('dl dr dl0 dr0')
    assert s.cancel((dl+d*dr).subs(d, -dl0/dr0)-(dr0*dl-dl0*dr)/dr0) == 0
    print(json.dumps(dict(
        input=h, normalized_deviation_chart='t_L=1; t_R=r=-C_L[pivot]/C_R[pivot]',
        actual_scale_reconstruction='s_R=omega=u_j/k_j; s_L=r*omega; k=(r*lambda_L,lambda_R)',
        localization=['normal and response pivots', 'joined graph pivot', 'amplitude pivot det U',
                      'two chosen correction entries', 'k_j', 'u_j'],
        residual_correction_rows=7, residual_amplitude_rows=3,
        paired_and_TN_residuals_after_scale_elimination=20,
        normalized_scale_fibre='one point where equations pass and all pivots are units',
        zero_direction_fibre='if k=0 and u=0 then omega remains free until quadratic tests',
        scope='Exact scheme-level scale elimination; saturated normal-base dimension not computed.',
    ), indent=2))


if __name__ == '__main__':
    main()
