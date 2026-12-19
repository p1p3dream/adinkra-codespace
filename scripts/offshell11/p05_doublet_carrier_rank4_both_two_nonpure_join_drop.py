"""No joined inverse: test rank-three joined-graph rational residues."""
from collections import Counter
import hashlib
import json

import numpy as np

from p05_doublet_carrier_rank4_both_two_nonpure_transverse_residue import (
    P, constants, normal_points, projected_pairs, null, rr,
)
from p05_six_rank_four_tn_free_one_pure_curve import read


def prepare(c, n, h, tables):
    data = dict(pivot=[], amplitude=[], invisible=[])
    for i in (0, 1):
        z = np.array([-n[i][3], n[i][2]]) % P
        j = next(j for j in (0, 1) if z[j])
        data['pivot'].append(j)
        z = z*pow(int(z[j]), -1, P) % P
        data['amplitude'].append(np.outer(tables[i][:, 2+j], h[i]) % P)
        d = np.zeros((2, 2), dtype=np.int64)
        d[i] = z
        order = (1, 0) if i else (0, 1)
        data['invisible'].append(np.concatenate([d @ c['corr'][i][k] for k in order]) % P)
    return data


def linear(c, n, g, raw):
    """Columns: 16 independent graph-offset entries, followed by sL,tL,sR,tR."""
    def evaluate(v):
        gamma = v[:16].reshape(2, 2, 4)
        s = v[16:]
        y = [s[2*i]*raw['amplitude'][i]-s[2*i+1]*raw['invisible'][i] for i in (0, 1)]
        o = [(g[i] @ gamma[i]+y[i]) % P for i in (0, 1)]
        tn = np.column_stack([o[0][:2], o[0][2:]]) @ c['right'] % P
        u = np.column_stack([gamma[0], c['mu'] @ gamma[1]]) @ c['join'] % P
        d = np.concatenate([u[:, 4*j:4*j+4] @ c['profiles'][i][j] @ n[i] % P
                            for i in (0, 1) for j in (0, 1)])
        return np.r_[(o[0]-o[1]).flatten(), tn.flatten(), d] % P

    return np.column_stack([evaluate(v) for v in np.eye(20, dtype=np.int64)])


def quadratic(c, n, h, pivot, v):
    gamma, w = v[:16].reshape(2, 2, 4), v[16:]
    p = int(w[0]*w[1]) % P
    assert p == int(w[2]*w[3]) % P
    u = np.column_stack([gamma[0], c['mu'] @ gamma[1]]) @ c['join'] % P
    target = []
    for i in (0, 1):
        gm = c['mu'] if i else np.eye(2, dtype=np.int64)
        k = pivot[i]
        d = np.zeros((2, 2), dtype=np.int64)
        d[:, 1-k] = (-gm @ n[i][:2])*pow(int(n[i][3-k]), -1, P) % P
        side = []
        for j in ((1, 0) if i else (0, 1)):
            x = u[:, 4*j:4*j+4] @ c['profiles'][i][j] % P
            q = x[:, :2] @ gamma[i]+w[2*i]*np.outer(x[:, 2+k], h[i])
            side.append((q-p*(c['base'][i][j][4:6, :]+d @ c['corr'][i][j])) % P)
        target.append(np.column_stack(side))
    return np.r_[(target[0]-target[1]).flatten(), (target[0] @ c['right'] % P).flatten()] % P


def quotient(c, m, h, sides):
    """Replace G_i alpha_i+s_i A_i by an arbitrary four-column rho_i."""
    drop, extra = [], []
    for i in sides:
        j = next(j for j in range(4) if h[i][j])
        drop.extend([8*i+j, 8*i+4+j, 16+2*i])
        for k in range(4):
            v = np.zeros((4, 4), dtype=np.int64)
            v[k] = h[i]
            tn = np.zeros(4, dtype=np.int64) if i else (
                np.column_stack([v[:2], v[2:]]) @ c['right'] % P).flatten()
            extra.append(np.r_[(v if not i else -v).flatten(), tn, np.zeros(8, dtype=np.int64)])
    kept = [j for j in range(20) if j not in drop]
    return np.column_stack([m[:, kept], *extra])


def main():
    _, ah = read('p05_doublet_carrier_rank4_both_two_nonpure_axis_deformation-20261202.json',
                 'b637a53dcecf8c1a62c52dfbad367d06d74d9bb449ff07fe691a6fa6fafa53cb')
    prior, rh = read('p05_doublet_carrier_rank4_both_two_nonpure_transverse_residue-20261202.json',
                     '242c5e6596a36df674ab19f33eb0229a5b6d2f6cbb6791b28900f01851ce465f')
    c = constants(P)
    normals = normal_points()
    columns, hits = projected_pairs(c, normals)
    counts, left = Counter(), []
    minors = hashlib.sha256()
    for a, b in hits:
        n = [normals[a], normals[b]]
        h = [null(np.concatenate([columns[k][0, :, a, :], columns[k][1, :, b, :]]))
             for k in (0, 1)]
        if any(len(v) != 1 for v in h):
            continue
        h = [v[0] for v in h]
        e = np.stack([np.r_[h[0], [0]*4], np.r_[[0]*4, h[1]]]) @ c['join'] % P
        tables = [np.concatenate([e[:, 4*j:4*j+4] @ c['profiles'][i][j]
                                  for j in ((1, 0) if i else (0, 1))]) % P
                  for i in (0, 1)]
        g = [v[:, :2] for v in tables]
        join_rank = len(rr(np.column_stack(g))[1][1])
        if join_rank == 4:
            continue
        assert join_rank == 3
        counts['joined_rank_three_pairs'] += 1
        raw = prepare(c, n, h, tables)
        m = linear(c, n, g, raw)
        pivot = rr(m)[1]
        if len(pivot[1]) == 20:
            counts['full_20_minor'] += 1
            minors.update(f'{a},{b}:20:{pivot}\n'.encode())
            continue

        assert len(pivot[1]) == 19
        v = null(m)[0]
        gamma = v[:16].reshape(2, 2, 4)
        sc = v[16:]
        counts['offset_ghost' if not np.any(sc) else 'scale_boundary'] += 1
        assert sc[1] == sc[3] == 0 and not np.any(quadratic(c, n, h, raw['pivot'], v))
        active = [i for i in (0, 1) if sc[2*i]] if np.any(sc) else [
            i for i in (0, 1) if np.any(gamma[i])]
        q = quotient(c, m, h, active)
        qp = rr(q)[1]
        if len(active) == 1:
            assert q.shape == (28, 21) and len(qp[1]) == 21
            counts['single_side_21_minor'] += 1
            minors.update(f'{a},{b}:21:{qp}\n'.encode())
            continue
        assert q.shape == (28, 22) and len(qp[1]) == 21 and np.array_equal(*h)
        counts['two_side_remaining'] += 1
        left.append(dict(normals=[x.tolist() for x in n], kind='offset_ghost' if
                         not np.any(sc) else 'two_amplitude_boundary',
                         common_response=h[0].tolist(), line=v.tolist(),
                         graph_ranks=[len(rr(x)[1][1]) for x in g],
                         profile_ranks=[len(rr(x)[1][1]) for x in tables],
                         linear_minor=pivot, quotient_minor=qp))

    assert counts['joined_rank_three_pairs'] == prior['H_partition']['joined_graph_drop'] == 4171
    assert dict(counts) == dict(joined_rank_three_pairs=4171, full_20_minor=3863, offset_ghost=176,
                              single_side_21_minor=300, scale_boundary=132, two_side_remaining=8)
    assert sum(a['kind'] == 'offset_ghost' for a in left) == 4
    print(json.dumps(dict(
        inputs=[ah, rh], prime=P, i_image=5, counts=dict(counts),
        excluded_good_response_bad_graph_rational_pairs=4163,
        unit_minor_digest=minors.hexdigest(), unresolved=left,
        scope='Joined-rank-three rational reductions with good response and normal pivots; eight shared-response boundaries remain.',
    ), indent=2))


if __name__ == '__main__':
    main()
