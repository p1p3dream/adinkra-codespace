#!/usr/bin/env python3
"""Read one complete fixed-pair two-complement momentum quotient block."""
from argparse import ArgumentParser
from itertools import combinations
import json
from pathlib import Path
from time import monotonic

import p05_full32_metric_d9_momentum_promotion as P
import p05_full32_metric_d9_witness_stream as S


RADICAL = (0, 1, 2, 4, 5, 6)
ACTIVE = tuple(j for j in range(16, 32) if j not in (16, 18))
BASE = '0d518ef04688c72579401bc6d169d71f4fa79718eff64c1a64b8889dd0bc4ebf'
ARCHIVE = P.DIR / 'p05_full32_metric_d9_momentum_promotion-20261203.json'
W, D = S.W, S.D


def insertion(word, j):
    return tuple(sorted((*word, j))), (-1) ** sum(i < j for i in word)


def vector_read(reader, word, x):
    out = S.Z
    for j, a in ((16, W.ONE), (18, W.II)):
        if j in word:
            continue
        w, sign = insertion(word, j)
        out = W.add(out, W.sm(sign, W.mul(a, reader.h(W.mask(w), 0))))
    return S.X.mul(x, out)


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument('work', type=Path)
    p.add_argument('--cache', type=Path, default=Path('/tmp/p05-d9-sparse-131719'))
    p.add_argument('--sealed-high', type=Path, default=Path('/tmp/p05-d9-hook-panel-unread-130001'))
    p.add_argument('--nonzero-preflight', action='store_true',
                   help='test one new sextuple, prioritizing its signed-orbit representatives')
    p.add_argument('--panel', type=Path, help='evaluate only these preselected eight-label quotient words')
    p.add_argument('--fixed-chart', action='store_true',
                   help='accept the 25 preselected live words of the sealed 104-coordinate chart')
    args = p.parse_args()
    start = monotonic()
    S.L.START = start
    S.J.N.START = start
    assert P.W.digest(ARCHIVE) == BASE
    args.work.mkdir(exist_ok=False)
    root, _, _, _, x, ids, old, _, last, _ = S.data()
    engine = S.Engine(root, args.work, x, ids, old, last, args.sealed_high)
    for k, path in engine.right_work.items():
        S.J.inherit_cache(args.cache / ('rhs-' + k) / 'right-cache', path.work / 'right-cache')
    reader = S.C.O.O.Reader()
    rows = []
    plan = []
    if args.panel:
        assert not args.nonzero_preflight
        words=[tuple(w) for w in json.loads(args.panel.read_bytes())]
        assert (len(words)==25 if args.fixed_chart else 0<len(words)<=12)
        assert len(set(words))==len(words)
        assert all(len(w)==8 and w[:6]==tuple(sorted(set(w[:6]))) and 5 in w[:6]
                   and all(i<16 for i in w[:6]) and w[6:] in tuple(combinations(ACTIVE,2)) for w in words)
        radical=words[0][:6]
        if args.fixed_chart:
            import gzip
            chart=P.DIR/'p05_full32_metric_d9_compact_full_chart-20261203-ledger.json.gz'
            assert P.W.digest(chart)=='1782d31e0be0ddd070aea634272bc17b0107340740739f2196b5ad658d22cb7f'
            coordinates=json.loads(gzip.decompress(chart.read_bytes()))['coordinate_rows']
            assert words==[tuple(r['word']) for r in coordinates[52:] if 5 in r['word']]
            radical=None
        else:
            assert all(w[:6]==radical for w in words)
        first=[]
    else:
        radical = (0, 1, 2, 3, 4, 5) if args.nonzero_preflight else RADICAL
        first = [(17, 20), (17, 22), (19, 20), (19, 22), (24, 29), (24, 31), (26, 29)] if args.nonzero_preflight else []
        words=[radical+complement for complement in first + [q for q in combinations(ACTIVE, 2) if q not in first]]
    for word in words:
        plan.append((word, insertion(word, 16), insertion(word, 18)))
    assert len(plan) == len(words)
    chunks = [plan[:len(first)]] if first else []
    chunks += [plan[s:s+12] for s in range(len(first), len(plan), 12)]
    for batch in chunks:
        s = len(rows)
        # The archived columns read q0 D9 on the theta5-stripped word.
        # Reinsert -Theta on both q0 C10 and the prescribed -Theta y8.
        stripped=[tuple(i for i in r[0] if i != 5)
                  for a, b, c in batch for r in (b, c)]
        cols, diag = engine.read(stripped)
        for j, (word, (word16, s16), (word18, s18)) in enumerate(batch):
            target = []
            checks = []
            for mu, w, phase, c in ((W.ONE, word16, s16, cols[2*j]),
                                    (W.II, word18, s18, cols[2*j+1])):
                stripped = tuple(i for i in w if i != 5)
                theta_sign = -(-1) ** w.index(5)
                terms = [W.sm(theta_sign, reader.read_sparse(path, stripped)) for path in D.paths()]
                y9 = S.T.sumz(terms)
                vv = W.sm(theta_sign, vector_read(reader, stripped, x[21]))
                c = W.sm(theta_sign, c)
                c10 = W.add(c, vv)
                e = S.L.sub(c10, y9)
                # E=m wedge F, and no theta16/18 in this coefficient of F.
                target.append(W.sm(phase, W.mul(W.ONE if mu == W.ONE else W.neg(W.II), e)))
                checks.append(dict(raw_word=w, insertion_sign=phase, theta5_sign=theta_sign,
                                  prescribed_Y9_terms=S.L.stringify(terms),
                                  prescribed_Y9=D.stringify(y9), C10_cubic_hook=D.stringify(c),
                                  C10_vector=D.stringify(vv), defect=D.stringify(e)))
            assert target[0] == target[1], (word, target, checks)
            rows.append(dict(quotient_word=word, raw=checks, value=D.stringify(target[0])))
        files = args.work / f'batch-{s:02d}.json'
        files.write_text(json.dumps(dict(rows=rows[s:], projection=diag), indent=2) + '\n')
        print(len(rows), sum(any(S.L.g(z['value'])) for z in rows), reader.work, flush=True)
        if s == 0 and first and not any(any(S.L.g(z['value'])) for z in rows):
            break
    packed = [dict(file=q.name, sha256=P.W.digest(q)) for q in sorted(args.work.glob('batch-*.json'))]
    nonzero = [j for j, q in enumerate(rows) if S.L.g(q['value']) != S.Z]
    receipt = dict(schema='p05-d9-momentum-block-rhs-v1', promotion_sha256=BASE,
                   radical=radical, complementary_active=ACTIVE, stream_witness=S.SEAL,
                   rows=rows, nonzero_indices=nonzero, source_cofactor_work=reader.work, batches=packed,
                   complete_91_row_block=len(rows) == 91,
                   exact_insert_16_18_agreement=True, old_M_free_or_top_rows_read=False)
    if args.fixed_chart:
        import resource
        receipt.update(fixed_chart=True, seconds=monotonic()-start,
                       max_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                       children_max_rss_bytes=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
    (args.work / 'receipt.json').write_text(json.dumps(receipt, indent=2) + '\n')


if __name__ == '__main__':
    main()
