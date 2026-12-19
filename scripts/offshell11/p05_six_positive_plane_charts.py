"""Three rational charts covering every plane positive for the pinned G00."""
import argparse
import json
from hashlib import sha256
from itertools import combinations
from pathlib import Path

from p05_doublet_carrier_spin4_complement_extended16 import mf
from p05_doublet_carrier_spin4_returns import da, read
from p05_doublet_gauge_spin32 import s
from p05_doublet_uncontracted_active_dual_star import inertia
from p05_six_silent_one_form_exact import dm


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    receipt, rh = read('p05_doublet_carrier_spin4_complement_outer_plane-20261202.json',
                       'e9ddfb1cd8a3507c5898f9bd809cbfc1ebde7687279d3d791c6115704d5966c1')
    raw, mh = read('p05_doublet_carrier_spin4_complement_outer_plane_matrix-20261202.json',
                   receipt['witness_matrix_sha256'])
    G = mf(6, 6, raw['core_plane_coefficient_matrices'][0]['00'])
    assert inertia(G)['inertia'] == [3, 1, 2]
    A = G.to_Matrix()
    cols = []
    for j in range(6):
        v = s.eye(6)[:, j]
        for x, pivot in cols:
            v = v - x * s.cancel((x.H * A * v)[0] / pivot)
        pivot = s.simplify((v.H * A * v)[0])
        if pivot != 0:
            cols.append((v, pivot))
    assert len(cols) == 4
    cols.sort(key=lambda t: 0 if t[1]>0 else 1)
    assert [s.sign(t[1]) for t in cols] == [1, 1, 1, -1]
    null = G.nullspace(divide_last=True).transpose()
    D = dm(s.Matrix.hstack(*(x for x, _ in cols))).hstack(null)
    diag = dm(s.diag(*(a for _, a in cols), 0, 0))
    assert D.rank() == 6 and da(D)*G*D == diag
    def encode(M):
        return [[i,j,str(M.domain.to_sympy(v))] for (i,j),v in sorted(M.to_dok().items())]
    data = dict(outer_receipt_sha256=rh, source_matrix_sha256=mh,
                basis=encode(D), chart_covectors=encode(D.inv().extract([0,1,2],list(range(6)))),
                diagonal=encode(diag), inertia=[3,1,2], chart_row_pairs=list(combinations(range(3),2)),
                scope='For every G00-positive plane P the top three rows of D^-1 P have rank two. Otherwise a nonzero plane vector has nonpositive norm. Some displayed row pair can thus be normalized to identity. No coupled feasibility claim.')
    blob = (json.dumps(data, indent=2)+'\n').encode()
    args.out.write_bytes(blob)
    print(sha256(blob).hexdigest())


if __name__ == '__main__':
    main()
