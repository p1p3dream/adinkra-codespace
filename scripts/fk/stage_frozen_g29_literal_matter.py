#!/usr/bin/env python3
"""Stage the actual grade-29 literal matter map on metric-flat high frames."""

import argparse
from collections import Counter, defaultdict
import hashlib
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from check_frozen_g27_Cartan_actual_canary import add, eigenspaces, wedge
from check_frozen_g27_cartan_rank_dimensions import actual_fock, nsum, orbit, plus
from check_frozen_g29_high_head import ACT
from check_frozen_null_socle_source_preimage import PLAN_SHA, templates
from solve_descendant_reduced_null_module import derivative
from stage_frozen_g27_compact_Cartan_blocks import dual, vector_basis
from verify_descendant_prolongation_certificate import sha


def positions(mask):
    while mask:
        b = mask & -mask
        yield b.bit_length() - 1
        mask ^= b


def index(a):
    out = defaultdict(list)
    seen = Counter()
    for m, terms in a.items():
        f = m & 3
        assert f != 1 or terms == a[m ^ 3]
        if f == 1:
            continue
        seen[f] += 1
        for (h, mask), c in terms.items():
            active, rad = mask & ACT, mask >> 16
            assert (active.bit_count(), rad.bit_count()) == ((1, 2) if f == 2 else (0, 3))
            d = active.bit_length() - 1
            out[h, rad].append((m, d, c))
    assert seen == {0: 84, 2: 36, 3: 9}
    return out


def raw_column(H, R, f, bank, p, imag):
    rows = {}
    for h, x in H.items():
        for triple, y in R.items():
            assert triple.bit_count() == 3
            # Hodge complement into the ascending radical input word.
            s = (-1) ** sum(positions(triple))
            for tail in (-1, *positions(triple)):
                r = triple if tail < 0 else triple ^ (1 << tail)
                e = sum(j - (0 <= tail < j) for j in positions(r))
                q = s * (-1) ** e * x * y
                for form, d, c in bank.get((h, r), ()):
                    if tail < 0:
                        assert d == -1
                        add(rows, (form, -1, f), q * c, p)
                    else:
                        assert d >= 0
                        dest = f ^ (1 << (d // 2))
                        src, (real, phase) = derivative(d, dest)
                        assert src == f
                        # The active derivative passes 13 radical generators.
                        add(rows, (form, tail, dest), -q * c * (real + imag * phase), p)
    return rows


def forms(basis, p):
    out = []
    for k, key in ((2, 2), (3, 0), (1, 3)):
        for group in combinations(basis, k):
            w = nsum([q for q, _ in group])
            f = {0: 1}
            for _, v in group:
                f = wedge(f, v, p)
            out.append((key, w, {m | key: c for m, c in f.items()}))
    return out


def verify_weights(rows, w, action, fock, p, imag):
    for i, (a, b, _, rad) in enumerate(action):
        out = {}
        for (form, r, m), x in rows.items():
            add(out, (form, r, m), x * imag * fock[m][i], p)
            if r >= 0:
                new, z = rad[r]
                add(out, (form, new, m), z * x, p)
            if bool(form >> a & 1) != bool(form >> b & 1):
                change = form ^ (1 << a) ^ (1 << b)
                add(out, (change, r, m), 2 * x * (1 if form >> b & 1 else -1), p)
        assert out == {k: x * imag * w[i] % p for k, x in rows.items() if x * imag * w[i] % p}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('results', type=Path)
    ap.add_argument('stage', type=Path)
    ap.add_argument('manifest', type=Path)
    ap.add_argument('--prime', type=int, choices=(257, 509), required=True)
    ap.add_argument('--limit', type=int)
    args = ap.parse_args()
    p = args.prime
    imag = next(i for i in range(1, p) if i * i % p == p - 1)
    base = args.results / 'physical-fk-pure-primitive-source-20261119'
    paths = dict(clifford=base/'null-clifford-section-complete-fixture.json',
                 metric=base/'null-metric-clifford-fixture.json', plan=base/'strict-A3-formal-plan.bin')
    cl, metric = (json.loads(paths[k].read_text()) for k in ('clifford', 'metric'))
    assert sha(paths['plan']) == PLAN_SHA
    _, _, _, A = templates(cl, metric, paths['plan'].read_bytes(), 3, active_only=False)
    bank = index(A)
    h = eigenspaces(cl, 0, p, imag)
    rad = eigenspaces(cl, 16, p, imag)
    rad_dual = dual([(w, {d: c * (-1)**d % p for d, c in terms.items()})
                     for w, terms in rad], p)
    vf = forms(dual(vector_basis(p, imag), p), p)
    fock = actual_fock(cl)
    from check_frozen_g27_Cartan_actual_canary import target_cartan_action
    action = target_cartan_action(cl)
    inputs, outputs = defaultdict(list), defaultdict(list)
    for labels in combinations(rad, 3):
        u, R = nsum([w for w, _ in labels]), {0: 1}
        for _, col in labels:
            R = wedge(R, col, p)
        for w, H in h:
            v = plus(w, u)
            for f, z in fock.items():
                inputs[plus(v, z)].append((H, R, f))
    for key, w, vf0 in vf:
        rb = rad_dual if key == 2 else [((0, 0, 0, 0), {-1: 1})]
        for z, rd in rb:
            v = plus(w, z)
            for f, u in fock.items():
                outputs[plus(v, u)].append({(m, r, f): (x * y) % p
                                              for m, x in vf0.items() for r, y in rd.items()})
    assert sum(map(len, inputs.values())) == 8960 * 256
    assert sum(map(len, outputs.values())) == 669 * 256
    ws = sorted((w for w in outputs if w[0] >= w[1] >= w[2] >= w[3] >= 0),
                key=lambda w: len(outputs[w]) * len(inputs[w]))
    args.stage.mkdir(parents=True, exist_ok=True)
    blocks = []
    for w in ws[:args.limit]:
        X, Q = inputs[w], outputs[w]
        orb = orbit(w)
        assert all(len(inputs[z]) == len(X) and len(outputs[z]) == len(Q) for z in orb)
        P = defaultdict(list)
        for j, terms in enumerate(Q):
            for k, x in terms.items():
                P[k].append((j, x))
        mat = np.zeros((len(X), len(Q)), dtype='<u2')
        checks = set(range(min(24, len(X)))) | {len(X) * j // 29 for j in range(29)}
        checked_nonzero = 0
        for j, (H, R, f) in enumerate(X):
            y = raw_column(H, R, f, bank, p, imag)
            if j in checks:
                verify_weights(y, w, action, fock, p, imag)
                checked_nonzero += bool(y)
            sparse = {}
            for k, x in y.items():
                for r, z in P.get(k, ()):
                    add(sparse, r, x*z, p)
            for r, d in sparse.items():
                mat[j, r] = d
        arr = np.ascontiguousarray(mat.T)
        fn = args.stage/('w-'+'_'.join(map(str,w))+'.npy')
        with fn.with_suffix('.npy.tmp').open('wb') as stream:
            np.save(stream, arr, allow_pickle=False)
        fn.with_suffix('.npy.tmp').replace(fn)
        blocks.append(dict(doubled_weight=w, projection_rows=len(Q), source_columns=len(X),
                           target_rows=len(Q), orbit=len(orb), residue_dtype='uint16',
                           nonzero_columns_checked_for_weight=checked_nonzero,
                           rank_lower_bound=None, residue_matrix_sha256=hashlib.sha256(arr).hexdigest()))
        out = dict(schema='11d-grade29-literal-A3-Cartan-v1', prime=p, blocks=blocks,
                   all_orbits=len(ws), inputs={k:sha(v) for k,v in paths.items()})
        tmp = args.manifest.with_suffix('.tmp')
        tmp.write_text(json.dumps(out,indent=2)+'\n')
        tmp.replace(args.manifest)
        print(w, len(Q), len(X), flush=True)


if __name__ == '__main__':
    main()
