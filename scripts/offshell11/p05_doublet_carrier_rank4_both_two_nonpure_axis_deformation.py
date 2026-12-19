"""Unit-matrix exclusion of nonzero-scale deformations at rational axes."""
from collections import Counter
import hashlib
import json

import numpy as np

from p05_doublet_carrier_rank4_both_two_nonpure_transverse_residue import (
    P, constants, normal_points, projected_pairs, null, rr, lines,
)
from p05_six_rank_four_tn_free_one_pure_curve import read


def opposite_columns(c, n, h, active):
    """Columns multiplying the opposite graph-offset coefficient lambda."""
    other = 1-active
    jn, pf = c['join'], c['profiles']
    e = np.stack([np.r_[h[0], [0]*4], np.r_[[0]*4, h[1]]]) @ jn % P
    order = (1, 0) if other else (0, 1)
    g = np.concatenate([e[:, 4*j:4*j+4] @ pf[other][j] for j in order])[:, :2] % P
    v = (np.r_[[0]*4, h[active]] if other else np.r_[h[active], [0]*4]) @ jn % P
    r = [int(v[4*j:4*j+4] @ pf[i][j] @ n[i]) % P for i in (0, 1) for j in (0, 1)]
    assert any(r)
    middle_graph = c['mu'] if other else np.eye(2, dtype=np.int64)
    cols = []
    for j in (0, 1):
        o = np.outer(g[:, j], h[active]) % P
        shift = (np.concatenate([o[:2], o[2:]], axis=1) @ c['right'] % P).flatten()
        normals = np.outer(r, middle_graph[:, j]).flatten() % P
        cols.append(np.r_[shift, normals])
    return np.column_stack(cols)


def check_factorization(c, n, h):
    """A sign/coframe control away from the vanishing axis columns."""
    s, r, gamma, _ = lines(c, n, h)
    w = np.vstack([s, r])
    unit_checks = []
    for i in (0, 1):
        b = opposite_columns(c, n, h, i)
        j = next(j for j in range(4) if h[i][j])
        other = gamma[2*i, 1-i]
        lam = other[:, j]*pow(int(h[i][j]), -1, P) % P
        assert np.any(lam)
        assert np.array_equal(other, np.outer(lam, h[i]) % P)
        assert np.array_equal(w[:, 2*i], b @ lam % P)
        unit_checks.append(lam.tolist())
    return unit_checks


def main():
    axis, sh = read('p05_doublet_carrier_rank4_both_two_nonpure_axis_profile-20261202.json',
                    '2ed4d011c8dcfdff39923327fc6bc78ccb323c1279eecb93e4cd6de18ef5c50c')
    h_data, wh = read('p05_doublet_carrier_rank4_both_two_nonpure_offdiag_witness-20261202.json',
                      'dce315a14a695d4ab2506be65cb2fc574cae1ee463208cd3725093e35b66ec9d')
    c = constants(P)
    controls = [check_factorization(c, np.array(w['scale_branches'][0]['normal']),
                                    np.array(w['scale_branches'][0]['response']))
                for w in h_data['witnesses']]
    normal = normal_points()
    cols, hits = projected_pairs(c, normal)
    counts, minor_values = Counter(), Counter()
    digest, minor_digest = hashlib.sha256(), hashlib.sha256()
    for i, j in hits:
        h = [null(np.concatenate([cols[k][0, :, i, :], cols[k][1, :, j, :]]))
             for k in (0, 1)]
        if any(len(v) != 1 for v in h):
            continue
        h = [v[0] for v in h]
        e = np.stack([np.r_[h[0], [0]*4], np.r_[[0]*4, h[1]]]) @ c['join'] % P
        tables = [np.concatenate([e[:, 4*j:4*j+4] @ c['profiles'][i][j]
                                  for j in ((1, 0) if i else (0, 1))]) % P
                  for i in (0, 1)]
        rank = [len(rr(t)[1][1]) for t in tables]
        if 2 not in rank:
            continue
        if len(rr(np.column_stack([t[:, :2] for t in tables]))[1][1]) != 4:
            continue
        n = [normal[i], normal[j]]
        s, r, _, _ = lines(c, n, h)
        w = np.vstack([s, r])
        for active in (0, 1):
            if rank[active] != 2:
                continue
            assert rank[1-active] == 3 and not np.array_equal(*h)
            assert not np.any(w[:, 2*active])
            b = opposite_columns(c, n, h, active)
            j0 = 2*(1-active)
            a = np.column_stack([b, w[:, j0:j0+2]])
            rows, piv, d = rr(a)[1]
            assert piv == [0, 1, 2, 3] and d % P
            counts[str(2*active)] += 1
            minor_values[str(d)] += 1
            digest.update(f'{i},{j},{2*active}\n'.encode())
            minor_digest.update(f'{i},{j},{2*active}:{rows}:{d}\n'.encode())
    assert digest.hexdigest() == axis['axis_digest'] and counts == axis['axes']
    print(json.dumps(dict(
        inputs=[sh, wh], prime=P, i_image=5, nonzero_factorization_controls=controls,
        axis_counts=dict(counts), axis_digest=digest.hexdigest(),
        unit_minor_value_histogram=dict(sorted(minor_values.items(), key=lambda q: int(q[0]))),
        unit_minor_digest=minor_digest.hexdigest(),
        scope='All rational good-pivot amplitude axes admit no nonzero-scale deformation. Not a global exclusion.',
    ), indent=2))


if __name__ == '__main__':
    main()
