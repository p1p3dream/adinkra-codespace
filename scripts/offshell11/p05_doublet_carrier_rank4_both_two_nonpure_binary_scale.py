"""Exact binary scale elimination using the actual amplitude columns."""
import json

import sympy as s

from p05_six_rank_four_tn_free_one_pure_curve import read


def main():
    _, a = read('p05_doublet_carrier_rank4_both_two_nonpure_rank6_chart-20261202.json',
                'd12c415bf9dca32713b2a27e2f9ce8e95dd857534fa9f5831f5b9e66da7880e7')
    _, b = read('p05_doublet_carrier_rank4_both_two_nonpure_rank1_correction-20261202.json',
                'c27c3c4f3cb7a244f40191f41556669a84d554ff63d2ae6c06593484ddf5edf4')
    x, y, omega = s.symbols('x y omega')
    a0, a1, d0, d1, pa, qa = s.symbols('a0 a1 d0 d1 pa qa')
    p = x*a0+y*a1
    q = x*d0+y*d1
    # One chosen amplitude/read coordinate gives omega, all other rows stay.
    assert s.expand(pa*(q+omega*p)-p*(qa+omega*pa)-(pa*q-p*qa)) == 0
    assert s.cancel((q+omega*p).subs(omega, -qa/pa)-(pa*q-p*qa)/pa) == 0

    # A full three-row coefficient minor generates x^2,xy,y^2 in that localization.
    c = s.Matrix(3, 3, s.symbols('c0:9'))
    mon = s.Matrix([x*x, x*y, y*y])
    assert (c.adjugate()*(c*mon)-c.det()*mon).applyfunc(s.expand).is_zero_matrix

    # For two selected quadratics the four multiples x*f,y*f,x*g,y*g
    # give all cubics when their Sylvester determinant is a unit.
    f0, f1, f2, g0, g1, g2 = s.symbols('f0 f1 f2 g0 g1 g2')
    f, g = (f0*x*x+f1*x*y+f2*y*y), (g0*x*x+g1*x*y+g2*y*y)
    syl = s.Matrix([[f0, f1, f2, 0], [0, f0, f1, f2],
                    [g0, g1, g2, 0], [0, g0, g1, g2]])
    cube = s.Matrix([x**3, x*x*y, x*y*y, y**3])
    assert (syl*cube-s.Matrix([x*f, y*f, x*g, y*g])).applyfunc(s.expand).is_zero_matrix
    cross = s.Matrix([f0, f1, f2]).cross(s.Matrix([g0, g1, g2]))
    conic = cross[1]**2-cross[0]*cross[2]
    assert s.expand(syl.det()-conic) == 0
    assert s.expand(cross[0]**2*(cross[1]/cross[0])**2-cross[0]*cross[2]-conic) == 0

    # Four independent original columns give three independent exterior coefficients.
    cols = s.eye(4)
    pp = x*cols[:, 2]+y*cols[:, 0]
    qq = x*cols[:, 1]+y*cols[:, 3]
    coeff = []
    for i, j in [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]:
        p = s.Poly(pp[i]*qq[j]-pp[j]*qq[i], x, y)
        coeff.append([p.coeff_monomial(k) for k in (x*x, x*y, y*y)])
    assert s.Matrix(coeff).rank() == 3
    print(json.dumps(dict(
        inputs=[a, b], actual_columns=['M_sL', 'M_tL', 'M_sR', 'M_tR'],
        scale_parameterization='[sL:tL:sR:tR]=[y*omega:x:x*omega:y]',
        binary_pair=['P=x*M_sR+y*M_sL', 'Q=x*M_tL+y*M_tR'],
        normalized_fibre_pivot='omega=-Q_j/P_j; invert xy*P_j*Q_j',
        eliminated_ideal='P_j*Q_i-Q_j*P_i for all i, localized at xy*P_j*Q_j',
        coefficient_rank_three='unit ideal on each unit three-coefficient-minor chart',
        rank_two_pair_nonzero_resultant='unit ideal by the cubic Sylvester identity',
        rank_two_normal_equations='coefficient rank <=2; nu_1^2=nu_0*nu_2 for cross product of two independent rows',
        rank_two_ratio='y/x=nu_1/nu_0 when nu_0*nu_1 is a unit',
        four_independent_columns_imply_coefficient_rank_three=True,
        scope='Actual offset directions and reciprocity; bifurcation and scale fibres, not residual normal dimension.',
    ), indent=2))


if __name__ == '__main__':
    main()
