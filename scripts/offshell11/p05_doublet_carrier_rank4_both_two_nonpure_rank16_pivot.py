"""One structural transverse pivot for both right-hand sides."""
import json

import numpy as np
import sympy as s

from p05_doublet_carrier_rank4_both_two_nonpure_offdiag_witness import P, OUT, constants
from p05_doublet_carrier_rank4_both_two_nonpure_transverse_descent import matrices
from p05_doublet_carrier_rank4_both_two_nonpure_transverse_quotient import quotient
from p05_six_rank_four_tn_free_one_pure_curve import read


def main():
    old, wh = read('p05_doublet_carrier_rank4_both_two_nonpure_offdiag_witness-20261202.json',
                   'dce315a14a695d4ab2506be65cb2fc574cae1ee463208cd3725093e35b66ec9d')
    c = constants(P)
    tnrows = [1, 2, 3, 4, 6, 7, 8, 9]
    rows = [10, 25, *range(11, 15), *range(26, 30), *[tnrows[j] for j in c['cols']]]
    cols = [15, 17, *range(8), *range(8, 14)]
    rest = [j for j in range(30) if j not in rows]
    assert len(rows) == len(cols) == 16 and len(rest) == 14
    db = int(s.Matrix(np.column_stack([m[OUT] for m in c['middle']])).det()) % P
    dt = int(s.Matrix(c['tn'][:, c['cols']]).det()) % P
    assert db and dt
    cases = []
    for w in old['witnesses']:
        a = w['scale_branches'][0]
        p = np.array(w['projective_scales'])
        n, h = np.array(a['normal']), np.array(a['response'])
        gamma = np.array(a['gamma'])*pow(a['alpha'], -1, P) % P
        mat, rhs, product = matrices(c, n, h, p, gamma)
        tri = s.Matrix(mat[np.ix_(rows, cols)])
        d = int(tri.det()) % P
        assert d == int(n[0, 3]*n[1, 3])*db*dt*pow(product, 6, P) % P
        x = np.array((tri.inv_mod(P)*s.Matrix(rhs[rows, :]) % P).tolist(), dtype=np.int64)
        res = (rhs-mat[:, cols] @ x) % P
        assert not np.any(res[rows])
        assert np.any(res[rest, 0]) and np.any(res[rest, 1])
        for k, m in enumerate(np.eye(2, dtype=np.int64)):
            q = quotient(c, n, h, p, gamma, m)
            assert np.array_equal(res[[0, 5, 15, 20], k], -np.array(q['profile_residual']) % P)
        cases.append(dict(residue=w['residue']['param'], determinant=d, scale_product=product,
                          residual_rows_both_middles=res[rest].tolist()))
    print(json.dumps(dict(
        input=wh, prime=P, i_image=5, selected_rows=rows, selected_columns=cols,
        remaining_rows=rest, joined_physical_det=db, selected_tn_det=dt, cases=cases,
        scope='Structural rank-sixteen pivot and full residual ideal. No global chart saturation computation.',
    ), indent=2))


if __name__ == '__main__':
    main()
