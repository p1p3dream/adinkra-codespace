#!/usr/bin/env python3
"""Independently replay the sparse/GPU rank path over F257 on small controls."""
import argparse
import json
from pathlib import Path
import random
import struct
import subprocess

P = 257
MASK = 2**32-1


def mix(x):
    x = ((x ^ (x >> 16))*0x7feb352d) & MASK
    x = ((x ^ (x >> 15))*0x846ca68b) & MASK
    return x ^ (x >> 16)


def read_coo(path, m, n):
    b = path.read_bytes()
    magic, s = struct.unpack_from('<8sQ', b)
    assert magic == b'FKRCOO01' and len(b) == 16+8*s
    a = [[0]*n for _ in range(m)]
    for (k,) in struct.iter_unpack('<Q', b[16:]):
        c, r = divmod(k >> 16, m)
        assert not a[r][c] and k % 65536 < P
        a[r][c] = k % 65536
    return a


def write_coo(path, a):
    m = len(a)
    x = [((j*m+i) << 16) | row[j] for j in range(len(a[0]))
         for i, row in enumerate(a) if row[j]]
    path.write_bytes(struct.pack('<8sQ', b'FKRCOO01', len(x)) +
                     struct.pack('<'+'Q'*len(x), *x))


def rank(a):
    if not a:
        return 0
    a = [r.copy() for r in a]
    nd = 0
    for j in range(len(a[0])):
        i = next((k for k in range(nd, len(a)) if a[k][j]), None)
        if i is None:
            continue
        a[nd], a[i] = a[i], a[nd]
        t = pow(a[nd][j], -1, P)
        for r in a[nd+1:]:
            c = r[j]*t % P
            if c:
                r[j:] = [(x-c*y) % P for x, y in zip(r[j:], a[nd][j:], strict=True)]
        nd += 1
    return nd


def expected_sketch(a, n, d, seed):
    out = [[0]*n for _ in range(d)]
    for i, row in enumerate(a):
        for j in range(4):
            h = mix(i ^ mix((seed+j) & MASK))
            w = 1+(mix(h ^ 0x9e3779b9) & 255)
            dst = out[h % d]
            for k, v in enumerate(row):
                dst[k] = (dst[k]+w*v) % P
    return out


def main(peel, sketch, out, use_sanitizer=False):
    import os
    out.mkdir(parents=True, exist_ok=True)
    rng = random.Random(118900)
    controls = {}
    for m, n in [(16, 29), (37, 21), (101, 64), (3, 3)]:
        a = [[rng.randrange(1, P) if rng.randrange(6) == 0 else 0 for _ in range(n)] for _ in range(m)]
        # Two exact row dependencies for tall and wide controls.
        a[-1] = [(6*x+3*y) % P for x, y in zip(a[0], a[1], strict=True)]
        a[-2] = [(-4*x) % P for x in a[0]]
        controls[f'{m}x{n}'] = a
    controls['zero'] = [[0]*30 for _ in range(10)]
    controls['null-column'] = [[int(i == j) for j in range(19)] for i in range(18)]
    reports = {}
    for name, a in controls.items():
        m, n = len(a), len(a[0])
        want = rank(a)
        src = out/(name+'.coo')
        write_coo(src, a)
        results = []
        for cutoff in (0, n//3, n):
            tail = out/(name+'.tail.coo')
            meta = json.loads(subprocess.check_output([peel, str(m), str(n), src, str(cutoff), tail]))
            A = read_coo(tail, meta['tail_rows'], meta['tail_columns'])
            assert meta['sparse_rank']+rank(A) == want
            if not A:
                continue
            c = meta['tail_columns']
            d = 2*c+5
            seed = 539211
            expected = expected_sketch(A, c, d, seed)
            path = out/(name+'.sketch.u16c')
            pref = ['compute-sanitizer', '--error-exitcode', '19', '--tool', 'memcheck'] if use_sanitizer else []
            run = subprocess.check_output([*pref, sketch, str(len(A)), str(c), tail, str(d), str(seed), str(c)],
                                          env=dict(os.environ, FK_SKETCH_EXPORT=str(path)), text=True)
            v = [json.loads(line) for line in run.splitlines() if line.startswith('{')][0]
            expect_bytes = struct.pack('<'+'H'*(d*c), *(expected[i][j] for j in range(c) for i in range(d)))
            assert path.read_bytes() == expect_bytes
            assert v['rank_lower_bound'] == rank(expected) == rank(A)
            results.append(v)
        reports[name] = dict(expected_rank=want, device_replays=results)
    (out/'independent-controls.json').write_text(json.dumps(reports, indent=2)+'\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('peel', 'sketch', 'out'):
        parser.add_argument(name, type=Path)
    parser.add_argument('--memcheck', action='store_true')
    args = parser.parse_args()
    main(args.peel.resolve(), args.sketch.resolve(), args.out, args.memcheck)
