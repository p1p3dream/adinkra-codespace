"""Exhaustive unramified congruence jets at the eight joined-graph boundaries."""
from collections import Counter
from itertools import permutations
from math import prod
import hashlib
import json

import numpy as np

from p05_doublet_carrier_rank4_both_two_nonpure_offdiag_witness import (
    P, Jet, constants, inverse, rr, value,
)
from p05_six_rank_four_tn_free_one_pure_curve import read

DEPTH = 6
PERM = list(permutations(range(4)))
SIGN = [(-1)**sum(r[i] > r[j] for i in range(4) for j in range(i+1, 4)) for r in PERM]


def response_blocks(c):
    j, f, mod = c['join'], c['profiles'], c['mod']
    return np.array([[[j[4*k:4*k+4, 4*l:4*l+4] @ f[i][l] % mod
                       for l in (0, 1)] for i in (0, 1)] for k in (0, 1)])


def matrix(n, blocks, mod):
    return [np.array([blocks[k, i, j] @ n[i] % mod
                      for i in (0, 1) for j in (0, 1)]) for k in (0, 1)]


def determinant_4(m, mod):
    return sum(sg*prod(int(m[i,j]) for i,j in enumerate(seq))
               for sg, seq in zip(SIGN, PERM)) % mod


def normals(x):
    return [np.r_[1, x[:3]], np.r_[1, x[3:6]]]


def equations(c, blocks, x, offset_free, response_pivots, middle_pivots):
    mod = c['mod']
    Jet.mod = mod
    n = normals(x)
    response_tables = matrix(n, blocks, mod)
    h = []
    for t, (rs, cc, _) in zip(response_tables, response_pivots):
        j = next(j for j in range(4) if j not in cc)
        row = np.zeros(4, dtype=np.int64)
        row[j] = 1
        row[cc] = -value(inverse(t[np.ix_(rs, cc)])[0]) @ t[rs, j] % mod
        h.append(row)
    pd = [determinant_4(t, mod) for t in response_tables]
    v = np.insert(x[6:], offset_free, 1)
    gamma, scale = v[:16].reshape(2, 2, 4), v[16:]
    e = np.stack([np.r_[h[0], [0]*4], np.r_[[0]*4, h[1]]]) @ c['join'] % mod
    u = np.column_stack([gamma[0], c['mu'] @ gamma[1] % mod]) @ c['join'] % mod
    p = int(scale[0]*scale[1]) % mod
    recip = (p-scale[2]*scale[3]) % mod
    common, pinned, outer = [], [], []
    for i in (0, 1):
        order = (1, 0) if i else (0, 1)
        t = np.concatenate([e[:, 4*j:4*j+4] @ c['profiles'][i][j] % mod for j in order])
        k = middle_pivots[i]
        z = np.array([-n[i][3], n[i][2]]) % mod
        z = z*pow(int(z[k]), -1, mod) % mod
        dz = np.zeros((2, 2), dtype=np.int64)
        dz[i] = z
        y = (scale[2*i]*(np.outer(t[:, 2+k], h[i]) % mod)
             -scale[2*i+1]*np.concatenate([dz @ c['corr'][i][j] % mod for j in order])) % mod
        common.append((t[:, :2] @ gamma[i]+y) % mod)
        dev = np.zeros((2, 2), dtype=np.int64)
        gm = c['mu'] if i else np.eye(2, dtype=np.int64)
        dev[:, 1-k] = (-gm @ n[i][:2])*pow(int(n[i][3-k]), -1, mod) % mod
        out = []
        for j in order:
            row = u[:, 4*j:4*j+4] @ c['profiles'][i][j] % mod
            pinned.extend(row @ n[i] % mod)
            base = (c['base'][i][j][4:6, :]+dev @ c['corr'][i][j]) % mod
            out.append((row[:, :2] @ gamma[i]+scale[2*i]*(np.outer(row[:, 2+k], h[i]) % mod)-p*base) % mod)
        outer.append(np.column_stack(out))
    return np.r_[
        pd, (common[0]-common[1]).flatten(),
        (np.column_stack([common[0][:2], common[0][2:]]) @ c['right']).flatten(),
        pinned, recip, (outer[0]-outer[1]).flatten(), (outer[0] @ c['right']).flatten(),
    ] % mod


def digits_for_point(old, bound, all_blocks):
    n, v = np.array(old['normals']), np.array(old['line'])
    j = next(j for j, a in enumerate(v) if a)
    v = v*pow(int(v[j]), -1, P) % P
    point = np.r_[n[:, 1:].flatten(), np.delete(v, j)]
    resp = [rr(t)[1] for t in matrix(n, all_blocks[P], P)]
    mid = [next(k for k in (0, 1) if n[i, 3-k]) for i in (0, 1)]
    assert all(len(a[1]) == 3 for a in resp)

    def eval(x, mod):
        return equations(bound[mod], all_blocks[mod], x, j, resp, mid)

    f = eval(point, P*P)
    assert len(f) == 51 and len(point) == 25 and not np.any(f % P)
    jac = []
    for d in np.eye(25, dtype=np.int64):
        delta = eval(point+P*d, P*P)-f
        assert not np.any(delta % P)
        jac.append(delta//P % P)
    jac = np.array(jac).T
    r, pivot = rr(jac)
    cc = pivot[1]
    free = [j for j in range(25) if j not in cc]
    assert len(free) in (0, 1)
    homogeneous = np.zeros(25, dtype=np.int64)
    if free:
        homogeneous[free[0]] = 1
        homogeneous[cc] = -r[:len(cc), free[0]] % P
    moving = list(range(P)) if free else [0]
    history = []
    previous = [point]
    for k in range(1, DEPTH):
        p0, p1 = P**k, P**(k+1)
        post = []
        for x in previous:
            f = eval(x, p1)
            assert not np.any(f % p0)
            reduced, (_, pcols, _) = rr(np.column_stack([jac, -(f//p0)]))
            if pcols != cc:
                assert pcols == cc+[25]
                continue
            base = np.zeros(25, dtype=np.int64)
            base[cc] = reduced[:len(cc), 25]
            post.extend(x+p0*((base+a*homogeneous) % P) for a in moving)
        for child in post:
            ff = eval(child, p1)
            assert not np.any(ff), (old['normals'], p1, ff.tolist())
        scales = [np.insert(x[6:], j, 1)[16:].tolist() for x in post]
        dg = hashlib.sha256(json.dumps([x.tolist() for x in post], separators=(',', ':')).encode())
        history.append(dict(
            modulus=p1, plausible_jets=len(post), distinct_scales=len(set(map(tuple, scales))),
            zero_scale_vectors=sum(not any(s) for s in scales),
            nonzero_deviation_at_precision=sum(bool(s[1] or s[3]) for s in scales),
            jet_digest=dg.hexdigest(),
        ))
        previous = post
    assert all(a['nonzero_deviation_at_precision'] == 0 for a in history)
    return dict(
        kind=old['kind'], normals=old['normals'], offset_chart=j, response_pivots=resp,
        middle_pivots=mid, jacobian_minor=pivot, free_digits=free, history=history,
        final_chart_jets=[x.tolist() for x in previous],
    )


def main():
    old, sh = read('p05_doublet_carrier_rank4_both_two_nonpure_join_drop-20261202.json',
                   'df752993aa3e95ca090ddfaf9a8db4c4fffdb967fd12ef17da80fd457c7469a0')
    bound = {P**k: constants(P**k) for k in range(1, DEPTH+1)}
    blocks = {p: response_blocks(c) for p, c in bound.items()}
    cases = [digits_for_point(a, bound, blocks) for a in old['unresolved']]
    assert Counter(len(a['jacobian_minor'][1]) for a in cases) == {25: 6, 24: 2}
    print(json.dumps(dict(
        input=sh, prime=P, i_image=5, max_exponent=DEPTH,
        equation_count=51, chart_variable_count=25, cases=cases,
        scope='Finite unramified congruence jets; no characteristic-zero exclusion or lifted witness.',
    ), indent=2))


if __name__ == '__main__':
    main()
