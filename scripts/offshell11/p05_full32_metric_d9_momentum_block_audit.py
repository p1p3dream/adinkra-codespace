#!/usr/bin/env python3
"""Exact sign, signed transport and Cartan support checks for the 91-row block."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
from functools import reduce
from itertools import combinations, product
from pathlib import Path
import gzip
import hashlib
import json

import numpy as np

import p05_full32_metric_d9_momentum_promotion as S
import p05_full32_metric_b8_scalar_block as B
from p05_full32_metric_b8_scalar_seal import determinant

W = S.W
Z, I = W.ZERO, W.II
GROUP_SHA = 'ae9e7522690299375b06142862215da944a472b6d4f106d329707af435732471'
RADICAL = tuple(range(6))
REPS = ((17, 20), (17, 22), (19, 20), (19, 22), (24, 29), (24, 31), (26, 29))
BETA = (0, 1, 2, 4, 6, 7, 17, 19)
PAIRS = list(combinations([i for i in range(16, 32) if i not in (16, 18)], 2))


def load(p):
    return json.loads(p.read_bytes())


def gg(a):
    return tuple(map(Fraction, a))


def residue(a):
    x, y = map(Fraction, a)
    p = B.P
    return (x.numerator*pow(x.denominator, -1, p)
            +B.I*y.numerator*pow(y.denominator, -1, p)) % p


def add(items):
    return reduce(W.add, items, W.ZERO)


def literal_clifford():
    a = W.S.A
    f = 'h_spinor_1760_physical_join_v1'
    file = 'device_report.json.basis.bin'
    g = a.load(f, 16392, (11, 32, 32), 'i1', b'H1760MJ1', file).astype(np.int64)
    c = a.load(f, 16392 + 11264, (32, 32), 'i1', b'H1760MJ1', file).astype(np.int64)
    return g, c


def check_rhs(path):
    r = load(path)
    rows = {}
    work = 0
    for item in r['rows']:
        word = tuple(item['quotient_word'])
        assert word[:6] == tuple(r['radical']) and word[6:] in PAIRS and word not in rows
        val = gg(item['value'])
        assert len(item['raw']) == 2
        for raw, u, unit in zip(item['raw'], (16, 18), (W.ONE, W.neg(I)), strict=True):
            w = raw['raw_word']
            assert w == sorted((*word, u))
            assert raw['theta5_sign'] == -(-1) ** w.index(5)
            s = (-1) ** w.index(u)
            assert s == raw['insertion_sign']
            assert len(raw['prescribed_Y9_terms']) == 6
            y = add(map(gg, raw['prescribed_Y9_terms']))
            assert y == gg(raw['prescribed_Y9'])
            e = add((gg(raw['C10_cubic_hook']), gg(raw['C10_vector']), W.neg(y)))
            assert e == gg(raw['defect'])
            assert W.sm(s, W.mul(unit, e)) == val
            work += 1
        rows[word] = val
    assert len(rows) == 91 and work == 182
    assert r['nonzero_indices'] == [j for j, x in enumerate(rows.values()) if x != Z]
    return rows


def signed_transport(c, target):
    path = S.DIR / 'p05_full32_metric_c10_stripped_support-20261203-stabilizer.txt.gz'
    contents = gzip.decompress(path.read_bytes())
    assert hashlib.sha256(contents).hexdigest() == GROUP_SHA
    cp = np.argmax(abs(c), axis=0)
    cs = c[cp, range(32)]
    ops = []
    for ln in contents.decode().splitlines()[2:]:
        q = list(map(int, ln.split()))
        assert len(q) == 32
        p = [0]*16 + [16+q[j] for j in range(0, 32, 2)]
        if p[20] != 20:
            continue
        s = [0]*16 + [(-1)**q[j] for j in range(1, 32, 2)]
        for j in range(16, 32):
            p[cp[j]] = int(cp[p[j]])
            s[cp[j]] = int(s[j]*cs[p[j]]*cs[j])
        phase = (s[16], 0) if p[16] == 16 else (0, s[18])
        # Coefficients transform by inverse phase^3 times the spectator sign.
        assert W.mul(W.mul(phase, phase), W.mul(phase, phase)) == W.ONE
        if tuple(sorted(p[i] for i in RADICAL)) == RADICAL:
            ops.append((p, s, W.sm(s[20], phase)))
    left = set(PAIRS)
    kept, transports, forced = [], [], []
    for pair in PAIRS:
        if pair not in left:
            continue
        w = RADICAL + pair
        q = defaultdict(set)
        for p, s, phase in ops:
            r = tuple(p[j] for j in w)
            sign = (-1)**sum(a > b for a, b in combinations(r, 2))
            for j in w:
                sign *= s[j]
            tag = W.sm(sign, phase)
            u = tuple(sorted(r))
            q[u[6:]].add(tag)
            assert target[u] == W.mul(tag, target[w])
        left -= q.keys()
        if any(len(v) > 1 for v in q.values()):
            assert all(target[RADICAL+x] == Z for x in q)
            forced.extend(q)
        else:
            kept.append(pair)
            transports.append(sorted((x, next(iter(v))) for x, v in q.items()))
    assert tuple(kept) == REPS and not left
    assert len(forced) == 79
    return dict(setwise_ops=len(ops), representatives=kept, transported=transports,
                forced_zero_pairs=sorted(forced), group_sha256=GROUP_SHA)


def cartan(g, c):
    # Integral Gaussian torus eigenvectors. The norm 64 gives the literal
    # Xi; use 16 Xi and C_adapt/64 to keep all terms integral.
    eye = np.eye(16, dtype=np.complex128)
    X = np.zeros((32, 32), dtype=np.complex128)
    for b in (0, 16):
        J = [(g[i]@g[j])[b:b+16,b:b+16] for i, j in B.T.TORUS]
        for col, v in enumerate(B.T.SIGN):
            a = eye.copy()
            for e, j in zip(v, J):
                a = (eye-1j*e*j)@a
            X[b:b+16, b+col] = a[:, int(np.flatnonzero(a.any(axis=0))[0])]
    assert np.array_equal(X.conj().T@X, 64*np.eye(32))
    for j, (u, v) in enumerate(B.T.TORUS):
        torus = g[u]@g[v]
        diag = np.array([1j*s[j] for s in B.T.SIGN]*2)
        assert np.array_equal(torus@X, X*diag)
    boost = g[0]@g[1]
    assert np.array_equal(boost@X, X*np.array([-1]*16+[1]*16))
    x = X.conj().T/4
    cp = X.T@c@X/64
    assert np.all(np.count_nonzero(cp, axis=0) == 1)

    def ints(z):
        a, b = int(z.real), int(z.imag)
        assert z == complex(a, b)
        return a, b

    args = x[:,16] + 1j*x[:,18]
    spec = x[:,20]
    def indices(v):
        return [(int(j), ints(v[j])) for j in np.flatnonzero(v)]
    right = {}
    for (i,a),(j,b),(k,d),(l,e) in product(*([indices(args)]*3+[indices(spec)])):
        key = (*sorted((i,j,k)), l)
        W.push(right, key, W.mul(W.mul(a,b),W.mul(d,e)))
    right_wt = {sum(B.WW[i] for i in key) for key in right}

    def word(w):
        d = {0: W.ONE}
        left = cp@x
        for i in w:
            d = W.wedge(d, {1<<j: v for j,v in indices(left[:,i])})
        return d
    covector = {}
    for pair, phase in zip(REPS[:4], ((-1,0),(0,-1),(0,-1),(1,0)), strict=True):
        for k,v in word(RADICAL+pair).items():
            W.push(covector, k, W.mul(phase,v))
    left_wt = {sum(B.WW[i] for i in W.word(k)) for k in covector}
    assert right_wt.isdisjoint(left_wt) and len(covector) == 1024 and len(right) == 16
    return dict(D1_terms=len(covector), D1_weights=len(left_wt), lambda_spectator_terms=len(right),
                lambda_spectator_weights=len(right_wt), common_weights=0)


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument('rhs', type=Path)
    p.add_argument('--gauge', type=Path)
    p.add_argument('--s2', type=Path)
    p.add_argument('--weyl', type=Path)
    p.add_argument('--tail', type=Path)
    a = p.parse_args()
    target = check_rhs(a.rhs)
    g,c = literal_clifford()
    t = signed_transport(c,target)
    wt = cartan(g,c)
    vals = [Z]+[target[RADICAL+q] for q in REPS]
    d1 = [Z,(-1,0),(0,-1),(0,-1),(1,0),Z,Z,Z]
    d2 = [Z,Z,Z,Z,Z,(0,-2),(1,0),(1,0)]
    dot = lambda a,b: add(W.mul(c,d) for c,d in zip(a,b,strict=True))
    assert dot(d1,vals) == dot(d2,vals) == Z
    serialize = lambda v: [[str(c) for c in b] for b in v]
    out=dict(schema='p05-d9-momentum-block-audit-v1',rhs=W.digest(a.rhs),exact_reads=91,
             transport=t,cartan=wt,D1=serialize(d1),D2=serialize(d2),rhs_read=serialize(vals),
             target_in_D1_D2_kernel=True,all_42_top_reused=True,top_recomputed=False)
    if a.gauge:
        import p05_full32_metric_b8_traceless_block as T
        x = load(a.gauge)
        y = load(a.s2) if a.s2 else []
        gaus = [(-18,0),(18,0),Z,(0,18),Z,Z,Z,Z]
        A=[list(map(residue,gaus))]+[q['values'] for b in x for q in b.get('columns',[])]
        A += [q['values'] for b in y for q in b.get('cols',[])]
        N=np.asarray(A,dtype=np.int64).T
        assert not (np.asarray(list(map(residue,d1)))@N%B.P).any()
        m=T.minor(N)
        assert determinant(N[np.ix_(m['rows'],m['cols'])],B.P)==m['determinant']
        top_minor = 8949
        S.read_bound()
        out.update(gauge_receipt=W.digest(a.gauge),s2_receipt=W.digest(a.s2) if a.s2 else None,
                   displayed_gauge_columns=len(A),gauge_minor=m,gauge_representative_columns=N.T.tolist(),
                   known_closed_gauge_literal=serialize(gaus),
                   exact_coupled_row_count=42+m['rank'],
                   block_triangular_coupled_minor=top_minor*m['determinant'] % B.P,
                   target_only_residue_minor=T.minor(np.column_stack((N,list(map(residue,vals))))),
                   D2_on_displayed_residues=(np.asarray(list(map(residue,d2)))@N%B.P).tolist())
    if a.weyl:
        out.update(weyl_receipt=W.digest(a.weyl),weyl_test=load(a.weyl))
    if a.tail:
        out.update(projected_tail_receipt=W.digest(a.tail),projected_tail=load(a.tail))
    print(json.dumps(out,indent=2,sort_keys=True))


if __name__=='__main__':
    main()
