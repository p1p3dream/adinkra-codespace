#!/usr/bin/env python3
"""Stage literal metric and A3 highest-weight probes on the unchanged null source."""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from itertools import combinations
import json
from math import comb
from pathlib import Path
import time

import numpy as np

from check_frozen_flat_a3_injectivity import axpy
from check_frozen_g27_Cartan_actual_canary import eigenspaces, wedge
from check_frozen_g27_cartan_rank_dimensions import V, S, ZERO, actual_fock, exterior as char_ext, nsum, prodchar, symmetric
from check_frozen_null_socle_source_preimage import PLAN_SHA, get_chart, templates
from check_frozen_null_source_high_grades import FORMS, TRANS
from classify_frozen_g27_cartan_deficit import dimension
from frozen_g25_highest_packets import Packets, Rep, exterior, exterior_masks, square, wt_diff
from frozen_spin9_extremal import hw_mults, matrices
from run_g27_cartan_stonkbot import publish
from stage_frozen_g23_conditioned_minus1 import low_source_coordinates
from stage_frozen_g27_cartan_augment import H1_coords, RAD_OUT, independent, native, prepare
from stage_frozen_g27_compact_Cartan_blocks import dual, vector_basis
from stage_frozen_spin9_cuda_plan import write_plan
from verify_descendant_prolongation_certificate import sha


DEGREES = (2, 3, 3, 1, 2, 1)
RAD_OUT5 = RAD_OUT+[sum(1<<j for j in c) for c in combinations(range(16),5)]
RAD_OUT6 = RAD_OUT5+[sum(1<<j for j in c) for c in combinations(range(16),6)]
RAD_OUT7 = RAD_OUT6+[sum(1<<j for j in c) for c in combinations(range(16),7)]
RAD_OUT8 = RAD_OUT7+[sum(1<<j for j in c) for c in combinations(range(16),8)]
RAD_OUT9 = RAD_OUT8+[sum(1<<j for j in c) for c in combinations(range(16),9)]
RAD_OUT10 = RAD_OUT9+[sum(1<<j for j in c) for c in combinations(range(16),10)]
RAD_OUT_NUM = {mask: i for i, mask in enumerate(RAD_OUT10)}
RAD_BASE = tuple(sum(comb(16,j) for j in range(d+1)) for d in range(11))
assert RAD_BASE[-2] == len(RAD_OUT9) == 50643
assert RAD_BASE[-1] == len(RAD_OUT10) == 58651


class LiteralPackets(Packets):
    def __init__(self, cl, p, imag, shift, fast_radical_cache=None):
        v, _, r, f = matrices(cl, p)
        self.p, self.shift = p, shift
        self.f = Rep.from_dense(*f)
        self.F = defaultdict(list)
        for k, w in enumerate(self.f.w):
            self.F[w].append(k)
        V = Rep.from_dense(*v, [d for _, d in dual(vector_basis(p, imag), p)])
        R = Rep.from_dense(*r, [d for _, d in dual(eigenspaces(cl, 16, p, imag), p)])
        Z = Rep([ZERO], [([()], [()]) for _ in r[1]], [{0: 1}])
        Rs = []
        for k in (1, 2, 3):
            r = k+shift
            key = p,imag,r
            if fast_radical_cache is not None and key in fast_radical_cache:
                basis, G = fast_radical_cache[key]
                assert basis.w == R.w and basis.d == R.d and basis.g == R.g
            else:
                G = (exterior if fast_radical_cache is None else exterior_masks)(R,r,p)
                G.d = [{m:c*(-1 if (m&0xaaaa).bit_count()&1 else 1)%p
                        for m,c in d.items()} for d in G.d]
                if fast_radical_cache is not None:
                    fast_radical_cache[key] = R,G
            Rs.append(G)
        b = Rep(V.w, V.g, [{(1<<j)|3: c for j, c in d.items()} for d in V.d])
        x = Rep(V.w, V.g, V.d)
        A2 = exterior(V, 2, p)
        self.packets = [(0, exterior(V, 3, p), Rs[1]), (0, b, Rs[1]),
                        (1, A2, Rs[2]), (2, square(V, p), Rs[2]),
                        (3, A2, Rs[0]), (4, x, Rs[1]), (5, Z, Rs[0])]
        self.radical_weight_index = {}
        for _,_,R in self.packets:
            if R in self.radical_weight_index:
                continue
            bins = defaultdict(list)
            for j,w in enumerate(R.w):
                bins[w].append(j)
            self.radical_weight_index[R] = bins

    @lru_cache(maxsize=128)
    def coords(self,w):
        # Join weights before forming coordinate pairs. Sorting each radical
        # fibre recovers the original (packet, geometry, radical, Fock) order.
        pairs = {}
        out = []
        for pk,(_,G,R) in enumerate(self.packets):
            bins = self.radical_weight_index[R]
            for i,u in enumerate(G.w):
                z = wt_diff(w,u)
                key = R,z
                if key not in pairs:
                    pairs[key] = sorted((j,f) for F,ids in self.F.items()
                                        for j in bins.get(wt_diff(z,F),()) for f in ids)
                out.extend((pk,i,j,f) for j,f in pairs[key])
        return tuple(out)

    def projection(self, w, geo, compact=False):
        self.coords(w)  # Match the raw layout used by the extremal plan.
        ids = {g: j for j, g in enumerate(geo)}
        miss = np.array([DEGREES[k]+self.shift for k, _ in geo], dtype=np.uint8)
        base = [0]
        for k in miss:
            base.append(base[-1]+RAD_BASE[k]*256)
        cols = defaultdict(list)
        audit = defaultdict(list)
        for j, (k, u, v, f) in enumerate(self.coords(w)):
            mode, G, R = self.packets[k]
            for a, x in G.d[u].items():
                for m, c in R.d[v].items():
                    z = x*c % self.p
                    loc = base[ids[mode, a]]+RAD_OUT_NUM[m]*256+f
                    cols[loc].append((j, z))
                    audit[mode, a, m, f].append((j, z))
        terms = []
        if compact:
            # 256 Fock slots share a radical/geometry cluster. Only keys that
            # actually occur need offsets; the 4-word mask recovers their ranks.
            keys = np.asarray(sorted(cols),dtype=np.uint32)
            offsets = np.zeros(len(keys)+1,dtype=np.uint32)
            cluster,fock = keys>>8,keys&255
            n_cluster = base[-1]//256
            occupied = np.zeros(n_cluster*4,dtype=np.uint64)
            np.bitwise_or.at(occupied,cluster*4+(fock>>6),np.left_shift(np.uint64(1),(fock&63).astype(np.uint64)))
            bands = np.zeros(n_cluster+1,dtype=np.uint32)
            bands[1:] = np.bincount(cluster,minlength=n_cluster).astype(np.uint32)
            np.cumsum(bands,out=bands)
            for j,i in enumerate(keys,1):
                terms.extend(cols[int(i)])
                offsets[j]=len(terms)
            assert bands[-1]==len(keys) and offsets[-1]==len(terms)
            return (miss,np.array(base[:-1],dtype=np.uint32),offsets,np.array(terms,dtype=np.int32),
                    bands,occupied),audit
        offsets = np.zeros(base[-1]+1, dtype=np.uint32)
        for i, d in sorted(cols.items()):
            offsets[i+1] = len(d)
            terms.extend(d)
        np.cumsum(offsets, out=offsets)
        return (miss, np.array(base[:-1], dtype=np.uint32), offsets, np.array(terms, dtype=np.int32)), audit

    def sparse_projection(self,w):
        # The reference scatter uses only occupied Cartan keys and does
        # not need the full radical index beyond the old ten-hole cutoff.
        audit=defaultdict(list)
        for j,(k,u,v,f) in enumerate(self.coords(w)):
            mode,G,R=self.packets[k]
            for a,x in G.d[u].items():
                for m,c in R.d[v].items():
                    z=x*c%self.p
                    if z:audit[mode,a,m,f].append((j,z))
        return audit


def literal_rows(A, h, labels, p, missing, shift):
    rows = {(0, k): v for k, v in A.items() if k&3 in (0, 3)}
    for i, j in combinations(TRANS, 2):
        k = (1<<i)|(1<<j)
        a, b = (A.get(k|u, {}) for u in (2, 1))
        rows[1, k] = {x: c*pow(2, -1, p)%p for x, c in axpy(dict(a), b).items() if c%p}
        rows[3, k] = axpy(dict(a), b, -1)
    metric = {tuple(labels[k]): v for k, v in h.items()}
    def H(i, j):
        return metric.get((i, j), {})
    rows.update({(2, (a, b)): H(a, b) for a, b in FORMS})
    rows.update({(4, j): axpy(dict(H(0, j)), H(1, j), -1) for j in TRANS})
    rows[5, 0] = axpy(axpy(dict(H(0, 0)), H(0, 1), -2), H(1, 1))
    rows = {k: v for k, v in rows.items() if v}
    if missing is not None:
        assert all((mask>>16).bit_count() == missing-DEGREES[k]-shift for (k,_), v in rows.items() for _, mask in v)
    return rows


def build_bank(x):
    cl, metric, wire, boost, missing, shift, p = x
    _, h, _, A = templates(cl, metric, wire, boost, active_only=False)
    return literal_rows(A, h, metric['h_component_labels'], p, missing, shift)


def sample_budget(counts, rows, cap, cell_budget):
    if not cell_budget or rows*sum(counts) <= cell_budget:
        return counts
    cols = cell_budget//rows
    assert cols >= cap, (rows,cap,cols)
    wc = sum(counts)
    take = [cols*n//wc for n in counts]
    remainder = cols-sum(take)
    order = sorted(range(len(counts)), key=lambda i: (cols*counts[i])%wc, reverse=True)
    for i in order[:remainder]:
        take[i] += 1
    assert sum(take) == cols and all(0 <= j <= i for i,j in zip(counts,take,strict=True))
    return take


class SourceSampler:
    def __init__(self,F,H,R,p,degree):
        self.fibres = defaultdict(list)
        for f,w in F.items():
            self.fibres[w].append(f)
        self.H,self.R,self.p = H,R,p
        self.combos = [(c,nsum([R[j][0] for j in c])) for c in combinations(range(16),degree)]
        self.rw_count = Counter(w for _,w in self.combos)
        self.hw_count = Counter(w for w,_ in H)

    def count(self,w):
        # Only the requested weight is needed. Avoid multiplying the full
        # two source characters and then using a few of their coordinates.
        return sum(a*b*len(self.fibres.get(wt_diff(wt_diff(w,r),h),()))
                   for r,a in self.rw_count.items() for h,b in self.hw_count.items())

    def sample(self,w,choices,count):
        selected = iter(choices)
        next_index = next(selected,None)
        spans = {}
        off = 0
        out = []
        for combo,u in self.combos:
            if u not in spans:
                z = wt_diff(w,u)
                spans[u] = [(hx,f) for hw,hx in self.H for f in self.fibres.get(wt_diff(z,hw),())]
            fibre = spans[u]
            end = off+len(fibre)
            if next_index is not None and next_index<end:
                r = {0:1}
                for j in combo:
                    r = wedge(r,self.R[j][1],self.p)
                while next_index is not None and next_index<end:
                    h,f = fibre[next_index-off]
                    out.append((h,r,f))
                    next_index = next(selected,None)
            off = end
        assert next_index is None and off == count and len(out) == len(choices)
        return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for k in ('results', 'native', 'stage', 'manifest'):
        ap.add_argument(k, type=Path)
    ap.add_argument('--grade', type=int, choices=(25, 23, 21, 19, 17, 15, 13, 11), default=25)
    ap.add_argument('--limit', type=int)
    ap.add_argument('--skip', type=int, default=0)
    ap.add_argument('--weight', type=int, nargs=4, action='append')
    ap.add_argument('--exclude-weight', type=int, nargs=4, action='append', default=[],
                    help='Skip a separately certified doubled highest weight.')
    ap.add_argument('--oversample', type=int, default=6)
    ap.add_argument('--sample-seed',type=int,default=347952)
    ap.add_argument('--stage-pending-gib',type=int,default=0,
                    help='Wait at a block boundary while the completed raw scratch operands exceed this size.')
    ap.add_argument('--resume',action='store_true',
                    help='Verify and retain the exact staged prefix before continuing the same weight selection.')
    ap.add_argument('--cell-budget', type=int, default=0, help='Upper bound on the input rows times sample widths.')
    ap.add_argument('--compact-projections',action='store_true')
    ap.add_argument('--assembly-workers', type=int, choices=(1, 2, 4), default=4)
    args = ap.parse_args()
    shift = (25-args.grade)//2
    base = args.results/'physical-fk-pure-primitive-source-20261119'
    paths = dict(clifford=base/'null-clifford-section-complete-fixture.json',
                 metric=base/'null-metric-clifford-fixture.json', plan=base/'strict-A3-formal-plan.bin')
    proof = {k: sha(v) for k, v in paths.items()}
    assert proof['plan'] == PLAN_SHA
    cl, met = (json.loads(paths[k].read_text()) for k in ('clifford','metric'))
    wire = paths['plan'].read_bytes()
    p, imag = 257, 16
    W = actual_fock(cl)
    F = Counter(W.values())
    H, R = (eigenspaces(cl, j, p, imag) for j in (0, 16))
    assert [col[1][0][1] for col in get_chart(cl,-3)] == list(range(16,32))
    Hs = [R, low_source_coordinates(cl,p,imag), H1_coords(cl,H,p,imag), H]
    Q = LiteralPackets(cl,p,imag,shift)
    v = Counter(V)
    group = [prodchar(x, char_ext(S, d+shift)) for x,d in
             ((char_ext(V,3)+v,2), (char_ext(V,2),3), (symmetric(V,2),3), (char_ext(V,2),1), (v,2), (Counter({ZERO:1}),1))]
    target = prodchar(sum(group,Counter()),F)
    assert target.total() == (58192,208980,560168,1161524,1905072,2505646,2662660,2291718)[shift]*256
    highest = hw_mults(target)
    weights = sorted(highest,key=lambda w: target[w])
    assert sum(highest[w]*dimension(w) for w in weights) == target.total()
    if args.weight is not None:
        weights = [tuple(w) for w in args.weight]
        assert len(set(weights)) == len(weights) and all(highest[w] > 0 for w in weights)
    else:
        weights = weights[args.skip:args.skip+args.limit if args.limit is not None else None]
    excluded={tuple(w) for w in args.exclude_weight}
    assert excluded <= set(highest)
    weights=[w for w in weights if w not in excluded]
    print('literal target dimension',target.total(),'highest sectors',len(highest),'largest multiplicity',max(highest.values()),flush=True)
    jobs = [(cl,met,wire,b,j,shift,p) for j,b in enumerate((-3,-1,1,3),start=2+shift)]
    if args.assembly_workers == 1:
        banks = list(map(build_bank, jobs))
    else:
        with ProcessPoolExecutor(max_workers=args.assembly_workers) as pool:
            banks = list(pool.map(build_bank, jobs))
    geo = sorted({(k,x) for k,V,_ in Q.packets for d in V.d for x in d})
    assert set(geo) == set().union(*map(set,banks)) and len(geo)==220
    packed = [prepare(b,geo,p,imag) for b in banks]
    samplers = [SourceSampler(W,H0,R,p,j) for H0,j in zip(Hs,range(2+shift,6+shift),strict=True)]
    args.stage.mkdir(parents=True,exist_ok=True)
    reports = []
    if args.resume and args.manifest.is_file():
        old=json.loads(args.manifest.read_bytes())
        assert (old['source_grade'],old['prime'],old['inputs'])==(args.grade,p,proof)
        assert old['all_highest_sectors']==len(highest)
        reports=old['blocks']
        assert [tuple(z['doubled_highest_weight']) for z in reports]==weights[:len(reports)]
        for z in reports:
            row_path=args.stage/('w-'+'_'.join(map(str,z['doubled_highest_weight'])))
            for k in ('input','plan'):assert sha(row_path/f'{k}.bin')==z[f'{k}_sha256']
        weights=weights[len(reports):]
        print('verified existing staged prefix',len(reports),flush=True)
    for w in weights:
        if args.stage_pending_gib:
            limit=args.stage_pending_gib<<30
            said=False
            while True:
                raw_bytes=0
                for operand in args.stage.glob('w-*/*.bin'):
                    try:raw_bytes+=operand.stat().st_size
                    except FileNotFoundError:continue
                if raw_bytes < limit:break
                if not said:
                    print('waiting for rank consumer to archive staged operands',raw_bytes,flush=True)
                    said=True
                time.sleep(10)
        n = len(Q.coords(w))
        assert n == target[w]
        cap = highest[w]
        proj, check = Q.projection(w,geo,args.compact_projections)
        rng = np.random.default_rng(args.sample_seed)
        inputs = []
        avail = [sampler.count(w) for sampler in samplers]
        limits = [min(n, max(128,args.oversample*cap)) for n in avail]
        sample_sizes = sample_budget(limits,n,cap,args.cell_budget)
        checked = 0
        for j,sampler,bank,raw,count,n0 in zip(range(2+shift,6+shift),samplers,packed,banks,avail,sample_sizes,strict=True):
            if not n0:
                continue
            indices = sorted(rng.choice(count,n0,replace=False))
            c = sampler.sample(w,indices,count)
            a = native(c,bank,proj,n,p,j,args.native,(RAD_OUT,RAD_OUT,RAD_OUT5,RAD_OUT6,RAD_OUT7,RAD_OUT8,RAD_OUT9,RAD_OUT10)[shift])
            z = n0//2
            _, ref = independent(c[z],raw,check,p,imag)
            assert ref == {int(i): int(a[z,i]) for i in np.flatnonzero(a[z])}
            checked += 1
            inputs.append(a)
        if not inputs:
            raise ValueError(f'No frame samples at weight {w}; verify and exclude a structural zero separately')
        residue = np.ascontiguousarray(np.concatenate(inputs).T,dtype='<u2')
        where = args.stage/('w-'+'_'.join(map(str,w)))
        where.mkdir(exist_ok=True)
        matrix, plan = where/'input.bin', where/'plan.bin'
        residue.tofile(matrix)
        graph_count = write_plan(Q,w,n,residue.shape[1],plan)
        reports.append(dict(doubled_highest_weight=w, irrep_dimension=dimension(w),
                            highest_weight_joint_target_ceiling=cap,
                            highest_weight_target_multiplicities=dict(head=cap,T_b=0,U=0),
                            literal_precursor_no_curvature_rows=True,
                            packed_argument_bytes=sum(q.nbytes for q in proj),compact_projection_lookup=args.compact_projections,
                            sampled_source_count=residue.shape[1], raw_target_with_redundant_U=n,
                            sampled_columns_by_boost=sample_sizes, independent_assembly_checks=checked,
                            graph_count=graph_count, input_sha256=sha(matrix), plan_sha256=sha(plan)))
        publish(args.manifest, dict(schema='11d-frozen-null-precursor-spin9-highest-stage-v1',prime=p,
                                    source_grade=args.grade, all_highest_sectors=len(highest), inputs=proof, blocks=reports))
        print(w,n,cap,sample_sizes,graph_count,flush=True)


if __name__ == '__main__':
    main()
