"""Exhaust the good-pivot rational normal reductions over F_13, not extensions."""
from collections import Counter, defaultdict
import hashlib
from itertools import combinations, product
import json

import numpy as np

from p05_doublet_carrier_rank4_both_two_nonpure_offdiag_witness import P, constants, rr
from p05_six_rank_four_tn_free_one_pure_curve import read


def normal_points():
    p = np.array([[0]*j+[1]+list(t) for j in range(4)
                  for t in product(range(P), repeat=3-j)], dtype=np.int64)
    return p[np.any(p[:, 2:], axis=1)]


def projected_pairs(c, normals):
    join, frames = c['join'], c['profiles']
    blocks = np.array([[[join[4*k:4*k+4, 4*j:4*j+4] @ frames[i][j] % P
                         for j in (0, 1)] for i in (0, 1)] for k in (0, 1)])
    pairs = list(combinations(range(4), 2))
    dual = [pairs.index(tuple(k for k in range(4) if k not in a)) for a in pairs]
    sign = np.array([(-1)**(sum(a)-1) for a in pairs])
    columns, determinants = [], []
    for k in (0, 1):
        cols = np.stack([[normals @ blocks[k, i, j].T % P for j in (0, 1)] for i in (0, 1)])
        columns.append(cols)
        a, b = cols[:, 0], cols[:, 1]
        wed = np.stack([(a[:, :, i]*b[:, :, j]-a[:, :, j]*b[:, :, i]) % P
                        for i, j in pairs], axis=2)
        determinants.append((wed[0] @ (wed[1][:, dual]*sign).T) % P)
    return columns, np.transpose(np.where((determinants[0] == 0) & (determinants[1] == 0)))


def null(a):
    r, (_, pc, _) = rr(a)
    free = [k for k in range(a.shape[1]) if k not in pc]
    v = np.zeros((len(free), a.shape[1]), dtype=np.int64)
    for i, j in enumerate(free):
        v[i, j] = 1
        v[i, pc] = -r[:len(pc), j] % P
    return v


def lines(c, normal, h):
    """Return H and pinned-profile linear restrictions; keep quadratic data."""
    jn, pf, corr = c['join'], c['profiles'], c['corr']
    e = np.stack([np.r_[h[0], [0]*4], np.r_[[0]*4, h[1]]]) @ jn % P
    g, amp, invisible, piv = [], [], [], []
    for i in (0, 1):
        order = (1, 0) if i else (0, 1)
        rows = np.concatenate([e[:, 4*j:4*j+4] @ pf[i][j] for j in order]) % P
        g.append(rows[:, :2])
        z = np.array([-normal[i][3], normal[i][2]]) % P
        j = next(j for j in (0, 1) if z[j])
        piv.append(j)
        z = z*pow(int(z[j]), -1, P) % P
        amp.append(np.outer(rows[:, 2+j], h[i]) % P)
        d = np.zeros((2, 2), dtype=np.int64)
        d[i] = z
        invisible.append(np.concatenate([d @ corr[i][j] for j in order]) % P)

    t = np.column_stack(g)
    r, (_, pc, _) = rr(np.column_stack([t, np.eye(4, dtype=np.int64)]))
    if pc != [0, 1, 2, 3]:
        return None
    ti = r[:, 4:]
    s, norms, gm = [], [], []
    for k, y in enumerate((amp[0], -invisible[0], amp[1], -invisible[1])):
        q = ti @ (-y if k < 2 else y) % P
        gamma = [q[:2], -q[2:] % P]
        gm.append(gamma)
        o = (g[0] @ gamma[0]+(y if k < 2 else 0)) % P
        s.append((np.concatenate([o[:2], o[2:]], axis=1) @ c['right'] % P).flatten())
        u = np.column_stack([gamma[0], c['mu'] @ gamma[1]]) @ jn % P
        norms.append(np.concatenate([u[:, 4*j:4*j+4] @ pf[i][j] @ normal[i] % P
                                     for i in (0, 1) for j in (0, 1)]))
    return np.array(s).T, np.array(norms).T, np.array(gm), piv


def quadratic(c, n, h, w, gammas, piv):
    """Evaluate paired and kernel quadratics on the closed scale incidence."""
    gamma = np.einsum('i,ijkl->jkl', w, gammas) % P
    u = np.column_stack([gamma[0], c['mu'] @ gamma[1]]) @ c['join'] % P
    p = int(w[0]*w[1]) % P
    assert p == int(w[2]*w[3]) % P
    tables = []
    for i in (0, 1):
        order = (1, 0) if i else (0, 1)
        gm = c['mu'] if i else np.eye(2, dtype=np.int64)
        d = np.zeros((2, 2), dtype=np.int64)
        k = piv[i]
        d[:, 1-k] = (-gm @ n[i][:2])*pow(int(n[i][3-k]), -1, P) % P
        rows = []
        for j in order:
            z = u[:, 4*j:4*j+4] @ c['profiles'][i][j] % P
            rows.append((z[:, :2] @ gamma[i]+w[2*i]*np.outer(z[:, 2+k], h[i])
                         -p*(c['base'][i][j][4:6, :]+d @ c['corr'][i][j])) % P)
        tables.append(np.column_stack(rows))
    return (tables[0]-tables[1]) % P, tables[0] @ c['right'] % P


def main():
    _, sh = read('p05_doublet_carrier_rank4_both_two_nonpure_transverse_quotient-20261202.json',
                 '101513527df740d8cdeed9a3a1818a2b91c98ab8590a391625900a24a8025fa3')
    c = constants(P)
    normals = normal_points()
    cols, hits = projected_pairs(c, normals)
    stats, cross, axis = Counter(), defaultdict(Counter), Counter()
    dig = hashlib.sha256()
    h_units = []
    for i, j in hits:
        n = [normals[i], normals[j]]
        h = [null(np.concatenate([cols[k][0, :, i, :], cols[k][1, :, j, :]]))
             for k in (0, 1)]
        if any(len(row) != 1 for row in h):
            stats['response_rank_drop'] += 1
            continue
        h = [row[0] for row in h]
        b = lines(c, n, h)
        if b is None:
            stats['joined_graph_drop'] += 1
            continue
        s, r, gamma, pivot = b
        old = null(s)
        if not len(old):
            stats['H_no_scale_line'] += 1
            continue
        if len(old) == 1:
            a, b, v, w = map(int, old[0])
            if (a*b-v*w) % P:
                stats['H_reciprocal_fails'] += 1
                continue
            stage = 'H_nonzero_product' if a*b % P else 'H_zero_product'
        else:
            stage = 'H_kernel_dimension_at_least_two'
        stats[stage] += 1

        new = null(np.vstack([s, r]))
        if not len(new):
            cross[stage]['combined_rank_four'] += 1
            if stage == 'H_nonzero_product':
                h_units.append([int(i), int(j)])
            continue
        assert len(new) == 1
        w = new[0]
        a, b, z, t = map(int, w)
        assert (a*b-z*t) % P == 0 and a*b % P == 0
        k = np.flatnonzero(w).tolist()
        assert k in ([0], [2])
        pair, nk = quadratic(c, n, h, w, gamma, pivot)
        assert not np.any(pair) and not np.any(nk)
        cross[stage]['closed_axis_boundary'] += 1
        axis[str(k[0])] += 1
        dig.update(f'{i},{j},{k[0]}\n'.encode())

    assert len(normals) == 2366 and len(hits) == 50514
    assert dict(stats) == dict(H_no_scale_line=38594, joined_graph_drop=4171, H_reciprocal_fails=3582,
                               H_zero_product=3616, H_nonzero_product=243,
                               response_rank_drop=226, H_kernel_dimension_at_least_two=82)
    assert axis == {'0': 1588, '2': 1588} and len(h_units) == 243
    print(json.dumps(dict(
        input=sh, prime=P, i_image=5, rational_normals_per_side=len(normals),
        projected_profile_pairs=len(hits), H_partition=dict(stats),
        transverse_partition={k: dict(v) for k, v in cross.items()},
        boundary_scale_axes=dict(axis), boundary_index_digest=dig.hexdigest(),
        nonzero_H_product_normal_indices=h_units,
        scope='Exhaustive rational special-fibre screen with good pivots and explicit unresolved axis boundaries. Not a global exclusion.',
    ), indent=2))


if __name__ == '__main__':
    main()
