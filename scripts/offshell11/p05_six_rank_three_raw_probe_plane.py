"""Exclude a raw six-probe line on either side of a simultaneous low graph mismatch."""
import json
from sympy import Matrix, zeros
from p05_doublet_carrier_spin4_complement_extended16 import mf
from p05_doublet_carrier_spin4_returns import read
from p05_six_silent_one_form_exact import dm


def main():
    meta, _ = read('p05_doublet_carrier_rank3_cross_pencil-20261202.json')
    data, _ = read('p05_doublet_carrier_rank3_cross_pencil_matrix-20261202.json',
                   meta['matrix_sha256'])
    sides = data['individual']
    assert len(sides) == 2
    deltas = [mf(16, 6, d['mismatch_adjoint_join']) for d in sides]
    receipts = []
    for d in sides:
        R = mf(18, 16, d['inv_elimination_basis']) * mf(16, 16, d['invertible_constant_T0']).inv()
        coeff = []
        for delta in deltas:
            transfer = (R * delta).to_Matrix()
            coeff.append([Matrix(9, 6, lambda row, col:
                                 transfer[6*(row//3)+col, 2*(row%3)+bit])
                          for bit in range(2)])
        # Column blocks (a,b) hold h_left[a] * h_right[b] * y^T.
        rows = []
        for side in range(2):
            for k in range(2):
                blocks = [coeff[side][(a,b)[side]] if (a,b)[1-side] == k
                          else zeros(9,6) for a in range(2) for b in range(2)]
                rows.append(Matrix.hstack(*blocks))
        A = dm(Matrix.vstack(*rows))
        assert A.shape == (36, 24)
        piv = list(A.transpose().rref()[1])
        assert len(piv) == 24
        det = A.extract(piv, list(range(24))).det()
        assert det
        receipts.append(dict(rank=len(piv), pivot_rows=piv, determinant=str(det)))
    print(json.dumps(dict(input_sha256=meta['matrix_sha256'], field='Q(i)',
                          matrix_shape=[36, 24], sides=receipts), indent=2))


if __name__ == '__main__':
    main()
