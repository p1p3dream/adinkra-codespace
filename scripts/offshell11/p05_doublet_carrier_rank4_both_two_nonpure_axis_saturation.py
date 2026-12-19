"""Exact cofactor-localized unit certificate for the two amplitude-axis charts."""
import json

import sympy as s

from p05_six_rank_four_tn_free_one_pure_curve import read


def symbols(prefix, m, n):
    return s.Matrix(m, n, s.symbols(f'{prefix}0:{m*n}'))


def zero(a):
    return a.applyfunc(s.expand).is_zero_matrix


def main():
    rank, rh = read('p05_doublet_carrier_rank4_both_two_nonpure_transverse_residue-20261202.json',
                    '242c5e6596a36df674ab19f33eb0229a5b6d2f6cbb6791b28900f01851ce465f')
    units, uh = read('p05_doublet_carrier_rank4_both_two_nonpure_axis_deformation-20261202.json',
                     'b637a53dcecf8c1a62c52dfbad367d06d74d9bb449ff07fe691a6fa6fafa53cb')
    assert rank['boundary_index_digest'] == units['axis_digest']
    assert rank['boundary_scale_axes'] == units['axis_counts'] == {'0': 1588, '2': 1588}
    w = symbols('n', 3, 3)
    x = symbols('x', 3, 1)
    cofactor = -w.adjugate(method='domain-ge')*x
    e = w.det(method='domain-ge')
    assert zero(w*cofactor+e*x)
    b = symbols('b', 4, 2)
    a, c, t = [symbols(i, 4, 1) for i in ('a', 'c', 'd')]
    lam = symbols('l', 2, 1)
    u, v, f = s.symbols('u v f')
    residual = b*lam + a*(u*v+f) + c*u + t*v
    linear = b.row_join(c).row_join(t+u*a)
    unknown = lam.col_join(s.Matrix([u, v]))
    rhs = residual-f*a
    assert zero(rhs-linear*unknown)
    d0 = b.row_join(c).row_join(t).det(method='domain-ge')
    d1 = b.row_join(c).row_join(a).det(method='domain-ge')
    assert s.expand(linear.det(method='domain-ge')-d0-u*d1) == 0
    adj = linear.adjugate(method='domain-ge')
    assert s.expand((adj*rhs)[3]-(d0+u*d1)*v) == 0
    assert s.expand(u*(adj*rhs)[3]-(d0+u*d1)*u*v) == 0
    print(json.dumps(dict(
        inputs=[rh, uh], axis_rational_residues=units['axis_counts'],
        chart_equations=[
            'a=1, dependent b=cd, (u,v)=(c,d)',
            'c=1, dependent d=ab, (u,v)=(a,b)',
        ],
        unit_pivots=['regular H denominators', 'three-column scale minor e',
                     'four-column pivot Delta=d0+u*d1'],
        cofactor_identity=True, residual_factorization=True,
        saturation_identity='u*e4^T*adj(E)*(r-f*M_dep)=Delta*u*v',
        saturated_ideal='unit in characteristic zero and over the localized split integral model',
        scope='Covered unit-pivot opens; not a claim about zero four-minors or all extension-field residues.',
    ), indent=2))


if __name__ == '__main__':
    main()
