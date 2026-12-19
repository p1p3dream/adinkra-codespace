"""Fixed six-row correction chart, certified on both known H components."""
import json

import numpy as np
import sympy as s

from p05_doublet_carrier_rank4_both_two_nonpure_axis_deformation import opposite_columns
from p05_doublet_carrier_rank4_both_two_nonpure_transverse_residue import P, constants, lines
from p05_six_rank_four_tn_free_one_pure_curve import read


def main():
    w, wh = read('p05_doublet_carrier_rank4_both_two_nonpure_offdiag_witness-20261202.json',
                 'dce315a14a695d4ab2506be65cb2fc574cae1ee463208cd3725093e35b66ec9d')
    _, ph = read('p05_doublet_carrier_rank4_both_two_nonpure_pinned_saturation-20261202.json',
                 '3a2678451d39ea70ade931eabae506df7413c075ea1f421b99447a97007f9739')
    c = constants(P)
    out = []
    for witness in w['witnesses']:
        a = witness['scale_branches'][0]
        n, h = np.array(a['normal']), np.array(a['response'])
        shift, normals, _, _ = lines(c, n, h)
        d = np.vstack([shift, normals])[:, [1, 3]]
        b = np.column_stack([opposite_columns(c, n, h, i) for i in (0, 1)])
        u, v = s.Matrix(b[:4]), s.Matrix(d[:4])
        lo, dev = s.Matrix(b[4:6]), s.Matrix(d[4:6])
        du = int(u.det()) % P
        top = (du*dev-lo*u.adjugate()*v) % P
        dc = int(top.det()) % P
        d6 = int(u.row_join(v).col_join(lo.row_join(dev)).det()) % P
        assert du and dc and d6 and (dc-du*d6) % P == 0
        out.append(dict(param=witness['residue']['param'], amplitude_det=du,
                        correction_numerator=[list(map(int, row)) for row in top.tolist()], correction_det=dc,
                        combined_det=d6))
    assert [(x['amplitude_det'], x['correction_det'], x['combined_det']) for x in out] == [
        (5, 7, 4), (9, 9, 1),
    ]
    # Explicit symbolic determinant identity for the *same* first six rows.
    u, v, lo, dev = (s.Matrix(a, b, s.symbols(f'{n}0:{a*b}')) for n, a, b in (
        ('u', 4, 4), ('v', 4, 2), ('w', 2, 4), ('z', 2, 2)
    ))
    t = u.row_join(v).col_join(lo.row_join(dev))
    d = u.det(method='domain-ge')
    cor = d*dev-lo*u.adjugate(method='domain-ge')*v
    left = s.eye(4).row_join(s.zeros(4, 2)).col_join(
        (-lo*u.adjugate(method='domain-ge')).row_join(d*s.eye(2)))
    assert (left*t-u.row_join(v).col_join(s.zeros(2,4).row_join(cor))).applyfunc(s.expand).is_zero_matrix
    # The two block-triangular determinants give d^2 det(t)=d det(cor).
    print(json.dumps(dict(
        inputs=[wh, ph], prime=P, i_image=5, first_pivot_rows=list(range(4)),
        second_pivot_rows=[4, 5], fixed_minor_identity=True, cases=out,
        scope='One fixed exact obstruction nonzero on each feasible surface component containing a certified H witness.',
    ), indent=2))


if __name__ == '__main__':
    main()
