"""Decide the exceptional rank-(2,2) physical-slot coordinates on the two mixed original graphs."""
from itertools import combinations
import json

import sympy as s
from p05_doublet_carrier_spin4_complement_extended16 import mf
from p05_doublet_carrier_spin4_returns import read
from p05_six_rank_four_mixed_both_full_slots import main as graph_atlas


def row_kernel(A):
    return s.Matrix.hstack(*A.T.nullspace()).T


def decide(i, side, roots, graph_vars, amps, M, T, S, E, vals, F, G):
    tn, _ = read('p05_doublet_carrier_rank3_tn_no_zero_escape-20261202.json')
    A, B = (mf(6, 4, a).to_Matrix() for a in tn['cases'][i]['outer_maps'])
    nt = s.Matrix.hstack(*A.row_join(B).nullspace())
    assert nt.shape == (8, 2)
    for root in roots:
        def ev(a):
            return a.subs(dict(zip(graph_vars, (1, s.Rational(root)))))
        ts = list(map(ev, T))
        m = ev(M)
        assert m.rank() == 1
        coeff = m.nullspace()[0]
        k = coeff.T * ev(E)
        r = [t.rank() for t in ts]
        assert sorted(r) == [2, 3] and ts[0].col_join(ts[1]).rank() == 4
        good, bad = r.index(3), r.index(2)
        # The good slot spans the common readout plane. The bad readouts
        # of E therefore lie on the line where the two slot images meet.
        kval = [ev(w).subs(dict(zip(amps, coeff))) for w in vals]
        assert kval[bad].rank() == 1 and (kval[bad]*ts[good].nullspace()[0]).is_zero_matrix
        plane = kval[0].col_join(kval[1])
        assert plane.rank() == 2
        ann = s.Matrix.hstack(*plane.nullspace())
        slots = [row_kernel(t*ann)*ev(a) for t,a in zip(ts,S)]
        assert [w.rows for w in slots] == [2, 2]
        U = slots[0].col_join(slots[1])
        piv = k.col_join(U).T.rref()[1]
        assert len(piv) == 4 and piv[0] == 0 and U.rank() == 4
        z = s.symbols('z:3')
        v = s.Matrix([z])*U[[j-1 for j in piv[1:]], :]
        h = v*F
        stack = h.col_join(k*G).col_join(v*G)
        eq = [(h*nt[:4,:]).col_join(h*nt[4:,:]).det()]
        eq += [stack[:,js].det(method='domain-ge') for js in combinations(range(4),3)]
        polys = [s.Poly(w,*z,extension=s.I) for w in eq]
        eq = [w.monic().as_expr() for w in polys if not w.is_zero]
        assert all(w.is_homogeneous and w.total_degree()==2 for w in polys if not w.is_zero)
        for j in range(3):
            basis = s.groebner([w.subs(z[j],1) for w in eq],*[v for v in z if v!=z[j]],extension=s.I)
            assert list(basis) == [1]
        yield dict(rank_two_original_side=side, graph_coordinate=root, slot_readout_ranks=r,
                   common_plane_rank=2, preimage_dimensions=[2,2], quotient_frame_rows=piv,
                   nonzero_quadratics=len(eq), affine_patch_bases=[[1],[1],[1]])


if __name__ == '__main__':
    _, digest = read('six-rank-four-mixed-both-full-slots-20261202.json',
                     '5175367c9e52cb43c0b6eb6825aafdee9b2877a1e110dac9cff76bb3f2eb7c0e')
    cases = graph_atlas(decide)
    assert len(cases) == 4
    print(json.dumps(dict(graph_receipt=digest, cases=cases, field='Q(i)',
                          scope='mixed original ranks, both physical slot projections rank two'),indent=2))
