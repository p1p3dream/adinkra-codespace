"""Exact reversal rigidity at the eight shared-response boundary residues."""
import json

import numpy as np
import sympy as s

from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import MB, Hn, Dlt, mu
from p05_doublet_carrier_rank4_both_two_nonpure_join_boundary_jets import (
    P, constants, response_blocks, matrix, equations, rr,
)
from p05_doublet_carrier_rank4_both_two_nonpure_join_drop import prepare, linear
from p05_doublet_carrier_rank4_both_two_nonpure_transverse_residue import null
from p05_six_rank_four_tn_free_one_pure_curve import J, OUT, read


def literal_reversal():
    swap = s.zeros(8)
    swap[:4, 4:], swap[4:, :4] = s.eye(4), s.eye(4)
    r = J.inv()*swap*J
    assert r*r == s.eye(8) and mu == -s.eye(2)
    eye = s.eye(8)
    for i in (0, 1):
        for j in (0, 1):
            a, b = 4*j+2*i, 4*(1-j)+2*(1-i)
            assert r*eye[:, a:a+2] == -eye[:, b:b+2]
            assert r*MB[i][j][OUT, :] == MB[1-i][1-j][OUT, :]
            assert Hn[i][j] == Hn[1-i][1-j]
            assert Dlt[i][j] == Dlt[1-i][1-j]
    return r


def offsets_reverse(v):
    return np.r_[-v[8:16], -v[:8], v[18:20], v[16:18]]


def normals_reverse(x):
    return np.r_[x[3], -x[4:6], x[0], -x[1:3]]


def local_test(case, c, cp, blocks, blocksp):
    n = np.array(case['normals'])
    v = np.array(case['line'])
    j = next(j for j, x in enumerate(v) if x)
    v = v*pow(int(v[j]), -1, P) % P
    signed = offsets_reverse(v) % P
    eps = int(signed[j])
    assert eps in (1, P-1) and np.array_equal(signed, eps*v % P)
    eps = 1 if eps == 1 else -1

    x = np.r_[n[:, 1:].flatten(), np.delete(v, j)]
    assert np.array_equal(normals_reverse(x[:6]) % P, x[:6])
    response_tables = matrix(n, blocks, P)
    pivots = [rr(m)[1] for m in response_tables]
    hs = [null(m) for m in response_tables]
    assert all(len(h) == 1 for h in hs) and np.array_equal(*hs)
    h = [h[0] for h in hs]
    mid = [next(k for k in (0, 1) if n[i, 3-k]) for i in (0, 1)]
    assert mid[0] == mid[1]

    def evaluate(z):
        return equations(cp, blocksp, z, j, pivots, mid)

    f = evaluate(x)
    assert not np.any(f % P)
    diffs = [evaluate(x+P*d)-f for d in np.eye(25, dtype=np.int64)]
    assert all(not np.any(d % P) for d in diffs)
    jac = np.column_stack(diffs)//P % P
    tangent = null(jac)
    assert len(tangent) <= 1
    transformed = []
    for tangent_row in tangent:
        dv = offsets_reverse(np.insert(tangent_row[6:], j, 0))
        dv = (dv-v*dv[j])*eps % P
        out = np.r_[normals_reverse(tangent_row[:6]), np.delete(dv, j)] % P
        assert np.array_equal(out, tangent_row)
        transformed.append(out.tolist())

    e = np.stack([np.r_[h[0], [0]*4], np.r_[[0]*4, h[1]]]) @ c['join'] % P
    profiles = [np.concatenate([e[:, 4*k:4*k+4] @ c['profiles'][i][k]
                                for k in ((1, 0) if i else (0, 1))]) % P
                for i in (0, 1)]
    g = [t[:, :2] for t in profiles]
    m = linear(c, n, g, prepare(c, n, h, profiles))
    l = np.eye(10, dtype=np.int64)
    embed = np.vstack([l[:8], -eps*l[:8], l[8:], eps*l[8:]])
    sym_piv = rr(m @ embed % P)[1]
    assert len(sym_piv[1]) == 9
    return dict(
        normals=n.tolist(), kind=case['kind'], offset_chart=j, reversal_sign=eps,
        jacobian_rank=25-len(tangent), tangent_basis=tangent.tolist(),
        transformed_tangent=transformed, common_response=h[0].tolist(),
        symmetric_linear_minor=sym_piv,
    )


def main():
    frames, fh = read('p05_doublet_carrier_rank4_both_two_nonpure_join_drop-20261202.json',
                      'df752993aa3e95ca090ddfaf9a8db4c4fffdb967fd12ef17da80fd457c7469a0')
    _, jh = read('p05_doublet_carrier_rank4_both_two_nonpure_join_boundary_jets-20261202.json',
                 '9c5359f0485e7c8766c773e67a608f606b56598e16ad6346ad232bd78da15353')
    r = literal_reversal()
    c, cp = constants(P), constants(P*P)
    bl, blp = response_blocks(c), response_blocks(cp)
    cases = [local_test(case, c, cp, bl, blp) for case in frames['unresolved']]
    assert sum(a['jacobian_rank'] == 24 for a in cases) == 2
    print(json.dumps(dict(
        inputs=[fh, jh], prime=P, i_image=5, literal_outer_reversal=[
            list(map(str, row)) for row in r.tolist()],
        cases=cases,
        scope='Exact reversal forced in the eight local branches; not a nonzero-scale exclusion.',
    ), indent=2))


if __name__ == '__main__':
    main()
