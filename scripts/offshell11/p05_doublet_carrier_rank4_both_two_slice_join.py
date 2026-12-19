"""Bind the literal kernels used by the two non-pure TN-free slice join."""
import json

import sympy as s

from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import (
    Bmat, Dlt, Hn, ch, dh, rh, th,
)
from p05_six_rank_four_tn_free_one_pure_curve import OUT


def main():
    physical = Bmat[0][OUT, :].row_join(Bmat[1][OUT, :])
    tn = Hn[0][0][6:12, :].row_join(Hn[0][1][6:12, :])
    assert physical.det() != 0
    assert tn.rank() == 6
    assert all(b[4:12, :].is_zero_matrix for b in Bmat)
    assert all(Hn[0][j] == Hn[1][1-j] for j in (0, 1))
    assert all(h[OUT, :].is_zero_matrix for hh in Hn for h in hh)
    assert all(Dlt[0][j] == Dlt[1][1-j] for j in (0, 1))
    correction = s.Matrix.vstack(*Dlt[0])
    assert correction.det() != 0
    N = s.Matrix.hstack(*tn.nullspace())
    assert N.shape == (8, 2) and (tn*N).is_zero_matrix
    common_line_kernel = N[:4, :].row_join(N[4:, :])
    assert common_line_kernel.det() != 0
    data = dict(
        inputs=[ch, dh, rh, th],
        physical_join_det=str(physical.det()),
        tn_join_rank=tn.rank(),
        tn_pair_copy_full_span_det=str(common_line_kernel.det()),
        tn_right_kernel=[[str(x) for x in row] for row in N.tolist()],
        combined_invisible_correction_det=str(correction.det()),
        middle_outer_zero_on_middle_and_tn=True,
        corrected_baseline_zero_on_physical_outer=True,
        corrected_baseline_and_invisible_corrections_reverse=True,
        scope='Literal structural inputs, not a feasibility or rank-locus decision.',
    )
    print(json.dumps(data, indent=2))


if __name__ == '__main__':
    main()
