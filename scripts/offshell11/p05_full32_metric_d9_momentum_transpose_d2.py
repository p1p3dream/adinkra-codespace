#!/usr/bin/env python3
"""Transpose only the outstanding D2 gauge read; do not replay a forward exterior cap."""
from argparse import ArgumentParser
from collections import defaultdict
from itertools import product
from pathlib import Path
from time import monotonic
import json

import numpy as np
import p05_full32_metric_d9_momentum_scalar_gauges as Q
import p05_full32_metric_d9_momentum_tensor_gauges as S
import p05_full32_metric_d9_momentum_project_d2 as J
import p05_full32_metric_b8_two_form_pilot as T
from p05_full32_metric_b8_traceless_shapovalov import read_highs, weyl

P = Q.P


def decomposable_packets(F):
    """Use D2=-i (24+i26) wedge (29+i31) after signed transport."""
    B,T0,W = Q.B,Q.T,Q.W
    con = W.LiteralWeyl(F)
    axes = F.F.Xi
    a = F.F.a
    vv = [a] + [axes[:,i] for i in range(6)]
    vv += [(axes[:,24]+B.I*axes[:,26])%P, (axes[:,29]+B.I*axes[:,31])%P]
    assert len(vv)==9
    nonzero = lambda v: [(int(i),int(v[i])) for i in np.flatnonzero(v)]
    aa = nonzero(a)
    spec = nonzero(axes[:,20])
    cover = [nonzero(F.F.C @ q % P) for q in vv]
    packets=[]
    for j,v in enumerate(vv):
        c0={0:1}
        for k,L in enumerate(cover):
            if k==j:continue
            d={}
            for m,c in c0.items():
                for i,u in L:
                    if not m>>i&1:B.push(d,m|1<<i,c*u*T0.sign_insert(m,i))
            c0=d
        cut=defaultdict(dict)
        for m,c in c0.items():cut[sum(Q.WW[k] for k in T0.subsets(m))][m]=c
        q=defaultdict(dict)
        for x,y,z,(u,h) in product(aa,aa,nonzero(v),spec):
            s=(*sorted((x[0],y[0],z[0])),u)
            B.push(q[sum(Q.WW[k] for k in s)],s,
                   -B.I*((-1)**j)*3*h*x[1]*y[1]*z[1])
        for w in sorted(q.keys()&cut.keys()):
            d,gs,U,_=con.transport(w)
            packets.append((0,w,d,con.poly(q[w],U),con.exterior_covector(cut[w],U),gs))
    return packets


def transpose_action(F):
    out = []
    for root in F.F.down:
        cols = [[] for _ in range(32)]
        for j, targets in enumerate(root):
            for i, c in targets:
                cols[i].append((j, c))
        # Literal single-factor transpose, then functorial exterior transpose.
        for j, targets in enumerate(root):
            for i, c in targets:
                assert dict(cols[i])[j] == c
        a = Q.B.B.ext_act
        for n in ((1 << 8)-1, ((1 << 8)-1)<<12):
            for m, c in a(n, root).items():
                assert a(m, cols).get(n, 0) == c
        out.append(cols)
    return out


def left_transpose(F, pl, evs, packets, rhs, limit):
    needed = set(rhs)
    for j in list(needed):
        while pl.path[j][1] >= 0:
            j = pl.path[j][1]
            needed.add(j)
    tr = transpose_action(F)
    buffers = defaultdict(dict)
    moves = peak = live = 0
    reads = [0]*len(evs)

    def add(d, m, c):
        nonlocal live, peak
        old = m in d
        Q.B.push(d, m, c)
        live += (m in d) - old
        if live > 2_000_000:
            raise RuntimeError(('D2 transpose live-entry cap', j, live, moves))
        peak = max(peak, live)

    for j in sorted(needed, reverse=True):
        q = buffers[j]
        for packet, scalar in rhs.get(j, {}).items():
            for m, c in packets[packet][4].items():
                moves += 1
                if moves > limit:
                    raise RuntimeError(('D2 transpose packet move cap', j, moves, limit, peak))
                add(q, m, scalar*c)
        _, parent, root = pl.path[j]
        if parent < 0:
            for i, e in enumerate(evs):
                reads[i] = (reads[i]+sum(c*e.get(m, 0) for m,c in q.items()))%P
        else:
            dst = buffers[parent]
            for m, c in q.items():
                terms = Q.B.B.ext_act(m, tr[root])
                moves += len(terms)
                if moves > limit:
                    raise RuntimeError(('D2 transpose root move cap', j, moves, limit, peak))
                for n,t in terms.items():
                    add(dst,n,c*t)
        live -= len(q)
        del buffers[j]
    assert not buffers and live == 0
    return reads, dict(moves=moves, peak=peak, nodes=len(needed))


def families(family):
    if family == '33100':
        f = T.TwoFrame()
        S.weyl = T.bivector_weyl
        d = Path('/tmp/p05_s2_two_form_33100_20261203/33100')
        h = json.loads((Q.DOC/'p05_full32_metric_b8_two_form_pilot-20261203.json').read_text())['highest']
        return f, d, {'E':h['left'],'R':h['right']}, (0,)
    f = Q.B.Frame()
    S.weyl = weyl
    d = Path('/tmp/p05_metric_b8_s2_frontier_20261203/'+family)
    blocks = json.loads((Q.DOC/'p05_full32_metric_b8_traceless_block-20261203.json').read_text())['blocks']
    cert = next(q['proof'] for q in blocks if q['weight']==family)
    if not (d/'E-highest.out').is_file():
        d = next(p.parent for p in Path('/tmp').glob(f'p05*/{family}/E-highest.out')
                 if Q.digest(p)==cert['E']['output_sha256'] and
                 (p.parent/'R-highest.out').is_file() and
                 Q.digest(p.parent/'R-highest.out')==cert['R']['output_sha256'])
    return f, d, cert, {'22100':(3,),'22200':(0,),'22210':(0,)}[family]


def main():
    a = ArgumentParser(description=__doc__)
    a.add_argument('out',type=Path)
    a.add_argument('--family',choices=('33100','22100','22200','22210'),required=True)
    a.add_argument('--decomposable', action='store_true')
    a = a.parse_args()
    start = monotonic()
    f,d,cert,chosen = families(a.family)
    h = tuple(map(int,a.family))
    e,r = read_highs(d,h,f,cert)
    pp = decomposable_packets(f) if a.decomposable else J.project(Q.packets(f,True)+Q.packets(f,False))
    pl = Q.FactoredPlan(f,h,{q[2] for q in pp})
    out = dict(family=a.family,highest=cert,packets=len(pp),decomposable=a.decomposable,
               reuse_of_archived_highest=True,gram=pl.stats(),columns=[])
    used = 0
    try:
        for j in chosen:
            rhs,pf = S.full_right(f,pl,r[j],pp,Q.CAP-used)
            used += pf['moves']
            out['active_right_copy'] = j
            out['right'] = pf
            v,l = left_transpose(f,pl,e,pp,rhs,Q.CAP-used)
            used += l['moves']
            out['columns'] += [dict(pair=(i,j), D2=v0) for i,v0 in enumerate(v)]
            out['left']=l
            if any(v):
                break
    except RuntimeError as exc:
        out['blocker']=repr(exc)
    out.update(completed_metered_moves=used, seconds=monotonic()-start)
    a.out.write_text(json.dumps(out,indent=2)+'\n')
    print(out['family'],out['columns'],out.get('blocker'),out.get('right'),out.get('left'),flush=True)


if __name__ == '__main__':
    main()
