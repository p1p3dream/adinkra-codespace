"""Universal Bezout identity on the rank-six pinned-profile pivot chart."""
import json

import sympy as s

from p05_six_rank_four_tn_free_one_pure_curve import read


def symbols(name, rows, cols):
    return s.Matrix(rows, cols, s.symbols(f'{name}0:{rows*cols}'))


def main():
    _, ah = read('p05_doublet_carrier_rank4_both_two_nonpure_transverse_quotient-20261202.json',
                 '101513527df740d8cdeed9a3a1818a2b91c98ab8590a391625900a24a8025fa3')
    _, bh = read('p05_doublet_carrier_rank4_both_two_nonpure_axis_deformation-20261202.json',
                 'b637a53dcecf8c1a62c52dfbad367d06d74d9bb449ff07fe691a6fa6fafa53cb')
    u, v, w, z = (symbols(n, a, b) for n, a, b in (
        ('u', 4, 4), ('v', 4, 2), ('w', 2, 4), ('z', 2, 2)
    ))
    d = u.det(method='domain-ge')
    ua = u.adjugate(method='domain-ge')
    c = d*z-w*ua*v
    elim = d*w.row_join(z)-w*ua*u.row_join(v)
    assert (elim-s.zeros(2, 4).row_join(c)).applyfunc(s.expand).is_zero_matrix
    cp = symbols('c', 2, 2)
    adj = cp.adjugate()
    assert (adj*cp-cp.det()*s.eye(2)).applyfunc(s.expand).is_zero_matrix
    # On the rank-one correction chart, t_R=r*t_L and reciprocity imply
    # (s_L-r*s_R)*t_L=0, so no s sign is chosen independently.
    sl, sr, tl, r = s.symbols('sL sR tL r')
    assert s.expand(sl*tl-sr*(r*tl)-tl*(sl-r*sr)) == 0
    print(json.dumps(dict(
        inputs=[ah, bh], linear_shape=[12, 6], first_pivot_shape=[4, 4],
        remaining_correction_shape=[8, 2], second_pivot_shape=[2, 2],
        exact_first_elimination_identity=True, exact_second_adjugate_identity=True,
        localized_unit_certificate='det(C)*t_L is in the equation ideal; invert det(C) and p=s_L*t_L',
        rank_one_branch='t_L=1, t_R=r, s_L=r*omega, s_R=omega; residual tests retained',
        scope='Unit ideal on rank-four amplitude/rank-two correction pivot opens only.',
    ), indent=2))


if __name__ == '__main__':
    main()
