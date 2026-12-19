#!/usr/bin/env python3
"""Stage the literal H28, zero-leading-metric top gravitino map for CUDA rank."""

import argparse
from collections import Counter
from functools import lru_cache
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
import json
from math import lcm
from pathlib import Path
import struct

from probe_frozen_null_next_frame_hook import exact_raw_metric_columns
from seal_corrected_77_vertex_parity import add, t_gamma, w_metric
from verify_frozen_physical_A3_socle_head import gamma_word

N, S = 11, 32
ALL = (1 << S)-1
COMPLEMENTS = [(0, 1, 2, 3), (0, 1, 4, 8), (0, 3, 5, 17), (1, 10, 18, 21),
               (0, 7, 16, 31), (2, 12, 19, 26), (3, 9, 20, 30), (4, 11, 13, 29)]
EXPANDED = [(7, 8, 11, 14), (8, 13, 26, 29), (9, 10, 13, 25), (1, 8, 12, 26),
            (4, 6, 15, 26), (8, 11, 17, 20), (8, 12, 14, 28), (0, 5, 16, 18),
            (7, 10, 17, 26), (2, 4, 12, 23), (10, 23, 27, 31), (11, 14, 16, 24)]
TAIL = [(0, 11, 25, 27), (3, 12, 16, 22), (2, 7, 21, 23), (5, 12, 18, 28)]


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def scaled_add(out, col, factor):
    for i, v in col.items():
        add(out, i, factor*v)


def exact_kernel(columns):
    # Exact rational column elimination with independent witnesses for each
    # free coordinate. Every witness is checked against the pre-elimination rows.
    basis = {}
    kernel = []
    for i, col in enumerate(columns):
        vec = {k: Fraction(v) for k, v in col.items()}
        certificate = {i: Fraction(1)}
        while vec:
            j = min(vec)
            if j not in basis:
                fac = 1/vec[j]
                basis[j] = ({k: fac*v for k, v in vec.items()},
                            {k: fac*v for k, v in certificate.items()})
                break
            scale = -vec[j]
            a, b = basis[j]
            scaled_add(vec, a, scale)
            scaled_add(certificate, b, scale)
        if not vec:
            den = lcm(*(v.denominator for v in certificate.values()))
            integer = {k: int(v*den) for k, v in certificate.items()}
            check = {}
            for k, v in integer.items():
                scaled_add(check, columns[k], v)
            assert not check and integer[i] == den
            assert all(j <= i for j in integer)
            kernel.append(integer)
    assert len(basis) + len(kernel) == len(columns)
    return len(basis), kernel


def raw_h_bases(cl):
    g = cl["gamma_columns"]
    cinv = cl["C_inverse_columns"]
    c = {t: (s, v) for s, (t, v) in enumerate(cinv)}
    columns = []
    for v in range(1, N):
        for s in range(S):
            j, a = cinv[s]
            k, b = g[v][j]
            z, d = g[0][k]
            s0, e = c[z]
            # The literal raw chart contracts an upper spatial Gamma and a
            # lower temporal Gamma, matching the already audited metric chart.
            column = [(v, s, 1), (0, s0, -a*b*d*e)]
            traced = {}
            for i, spin, sign in column:
                t, q = cinv[spin]
                u, x = g[i][t]
                add(traced, u, (-1 if i == 0 else 1)*sign*q*x)
            assert not traced
            columns.append(column)
    assert len(columns) == 320
    return columns


def literal_source(cl, wire):
    assert wire[:8] == b"FKSTRA31"
    g = cl["gamma_columns"]
    cinv = cl["C_inverse_columns"]

    @lru_cache(None)
    def gc(mask, spin):
        source, sig = cinv[spin]
        out, phase = gamma_word(g, tuple(a for a in range(N) if (mask >> a)&1), source)
        return out, -sig*phase*(-1 if mask&1 else 1)

    @lru_cache(None)
    def gc_inv(mask):
        inv = {j: (s, sign) for s in range(S) for j, sign in [gc(mask, s)]}
        assert len(inv) == S
        return inv

    plan = [r for r in struct.iter_unpack("<7i", wire[12:]) if r[1] == 0]
    assert len(plan) == 44550
    return g, cinv, gc, gc_inv, plan


def top_jets(cl, magnetic, complement):
    gamma, cinv, gc, inv, plan = magnetic
    comp = set(complement)
    rest = ALL ^ sum(1<<i for i in comp)

    def exterior_sign(prefix):
        invs = sum(i<j for i, j in combinations(prefix, 2))
        invs += sum((rest>>(i+1)).bit_count() for i in prefix)
        return (-1)**invs

    @lru_cache(None)
    def routes(k, l):
        vals = []
        for e in complement:
            d, sigma = gc(k, e)
            if d == e or d not in comp:
                continue
            for f in sorted(comp - {d, e}):
                a, = comp - {d, e, f}
                s, phase = inv(l)[f]
                spin, transport = cinv[a]
                sign = exterior_sign((a, d, e, f))
                vals.append((s, spin, 2*sigma*phase*transport*sign))
        return vals

    a3_jet = [[{} for _ in range(S)] for _ in range(N)]
    for mask, kind, k, l, v, axis, c in plan:
        assert kind == 0 and axis == 11
        for s, spin, weight in routes(k, l):
            add(a3_jet[v][s], (mask, spin), weight*c)
    return a3_jet, rest


def project_gamma_free(gamma, jet):
    twice = t_gamma(gamma, t_gamma(gamma, jet))
    scalar = t_gamma(gamma, twice)
    trace = w_metric(gamma, scalar)
    projected = {k: 11*v for k, v in twice.items()}
    scaled_add(projected, trace, -1)
    assert not t_gamma(gamma, projected)
    return {S*(m.bit_length()-1)+s: v for (m, s), v in projected.items()}


def pack_rank(path, matrices):
    jobs = []
    data = bytearray()
    for columns in matrices:
        jobs.append((len(data)//4, N*S, len(columns)))
        for row in range(N*S):
            for col in columns:
                data.extend(struct.pack("<i", col.get(row, 0)))
    with path.open("wb") as f:
        f.write(b"FKPRMR01"+struct.pack("<II", len(jobs), len(data)//4))
        for j in jobs:
            f.write(struct.pack("<III", *j))
        f.write(data)


def metric_h30_gate(metric_raw, labels, cl):
    gamma, cinv = cl["gamma_columns"], cl["C_inverse_columns"]
    eta = [-1] + [1]*(N-1)
    vec = [(0,)*5] + [tuple(sign*2*(i==j) for j in range(5))
                      for i in range(5) for sign in (-1, 1)]
    spin = list(product((-1, 1), repeat=5))
    orth = Counter(tuple(x+y for x,y in zip(v,w))
                   for v,w in combinations_with_replacement(vec, 2))
    orth[(0,)*5] -= 1
    rho = (9,7,5,3,1)
    char = Counter()
    for v, mult in orth.items():
        for s in spin:
            q = tuple(a+b+c for a,b,c in zip(v,s,rho))
            ab = tuple(map(abs,q))
            if not all(ab) or len(set(ab)) != 5:
                continue
            par = sum(z<0 for z in q) + sum(x<y for x,y in combinations(ab,2))
            w = tuple(x-y for x,y in zip(sorted(ab,reverse=True),rho))
            dyn = ",".join(map(str, (*( (w[i]-w[i+1])//2 for i in range(4)),w[-1])))
            char[dyn] += mult*(-1)**par
    assert {k:v for k,v in char.items() if v} == {"1,0,0,0,1":1,"2,0,0,0,1":1}

    def tau(h):
        v = {}
        for (a,b,s), z in h.items():
            k, c = gamma[a][s]
            add(v, (b,k), c*z)
            if a != b:
                k, c = gamma[b][s]
                add(v, (a,k), c*z)
        return v

    def insert(v):
        h = {}
        for (b,s), z in v.items():
            for a in range(N):
                k, c = gamma[a][s]
                add(h, (min(a,b),max(a,b),k), eta[a]*c*z*(2 if a==b else 1))
        return h

    for pair in combinations(range(S),2):
        rest = ALL ^ sum(1<<b for b in pair)
        for ix, col in enumerate(metric_raw):
            h = {}
            for (d,m), z in col.items():
                if d not in pair:
                    continue
                a, = set(pair)-{d}
                s, c = cinv[a]
                inv = int(a<d)+sum((rest>>(x+1)).bit_count() for x in pair)
                val = z*16
                assert val.denominator == 1
                add(h, (*labels[m],s), int(val)*c*(-1)**inv)
            tv = tau(h)
            if not tv:
                continue
            tf = {}
            for (b,k), v in tv.items():
                s, c = gamma[b][k]
                add(tf, s, c*v)
            assert not tf
            insert_trace = insert(tv)
            assert tau(insert_trace) == {k:13*v for k,v in tv.items()}
            primitive = {k:13*v for k,v in h.items()}
            scaled_add(primitive,insert_trace,-1)
            assert not tau(primitive)
            if primitive:
                a,b = min(tv),min(primitive)
                return dict(character={"10001":320,"20001":1760},
                            source_column=ix, degree30_complement=list(pair),
                            gamma_trace_witness=[list(a),tv[a]],
                            primitive_witness=[list(b),primitive[b]],
                            exact_metric_h31_tracefree_rank=2080,
                            conformal_scale_separate_rank=32)
    raise RuntimeError("no literal H30 metric projection witness")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--expanded", action="store_true")
    p.add_argument("--complete", action="store_true")
    args = p.parse_args()
    r, out = args.root, args.out
    out.mkdir(exist_ok=True, parents=True)
    base = r / "physical-fk-pure-primitive-source-20261119"
    files = dict(clifford=base/"null-clifford-section-complete-fixture.json",
                 metric=base/"null-metric-clifford-fixture.json",
                 plan=base/"strict-A3-formal-plan.bin",
                 parity=r/"physical-fk-corrected-77-vertex-parity-20261120/sealed.json")
    hashes = {k: digest(v) for k, v in files.items()}
    prior = json.loads(files["parity"].read_bytes())
    assert prior["input_sha256"]["leading_plan"] == hashes["plan"]
    assert prior["input_sha256"]["charge"] == hashes["clifford"]
    cl = json.loads(files["clifford"].read_bytes())
    metric = json.loads(files["metric"].read_bytes())
    metric_raw = list(exact_raw_metric_columns(cl, metric))
    bas = raw_h_bases(cl)
    gamma = cl["gamma_columns"]
    magnetic = literal_source(cl, files["plan"].read_bytes())
    rows = []
    records = []
    all_projections = []
    first_witness = None
    packets = COMPLEMENTS + (EXPANDED if args.expanded or args.complete else [])
    for batch, complement in enumerate(packets + (TAIL if args.complete else [])):
        jets, rest = top_jets(cl, magnetic, complement)
        pmap = {slot: i for i, slot in enumerate(complement)}
        metric_cols = []
        psi_cols = []
        for i, spec in enumerate(bas):
            mc = {}
            for (d, h), coefficient in metric_raw[i].items():
                if d not in pmap:
                    continue
                value = 16*coefficient
                assert value.denominator == 1
                sign = (-1)**((rest>>(d+1)).bit_count())
                add(mc, 66*pmap[d]+h, sign*int(value))
            metric_cols.append(mc)
            jet = {}
            for v, s, k in spec:
                scaled_add(jet, jets[v][s], k)
            psi_cols.append(project_gamma_free(gamma, jet))
        rank, ker = exact_kernel(metric_cols)
        output = []
        for colno, coeff in enumerate(ker):
            result = {}
            for i, x in coeff.items():
                scaled_add(result, psi_cols[i], x)
            output.append(result)
            if first_witness is None and result:
                i = min(result)
                first_witness = {"packet": batch, "relation": colno, "row": i,
                                 "unscaled_projector_coefficient": result[i],
                                 "integral_source": coeff}
        all_projections.extend(output)
        rows.append(dict(complement=complement, degree_28_input_mask=hex(rest),
                         exact_zero_order_metric_rank=rank, exact_kernel_dimension=len(ker),
                         nonzero_gamma_free_columns=sum(map(bool, output))))
        records.append(ker)
        print(json.dumps(rows[-1]), flush=True)
    assert first_witness is not None
    pack_rank(out/"metric-flat-rarita-rank.bin", [all_projections])
    kern_path = out/"exact-metric-nullspaces.json"
    kern_path.write_text(json.dumps(records, sort_keys=True, separators=(",", ":"))+"\n")
    result = dict(schema="11d-frozen-frame28-leading-metric-flat-top-Rarita-stage-v1",
                  input_sha256=hashes, packets=rows, row_order="11 vector axes x 32 fundamental spinors",
                  certified_source_kernel_columns=len(all_projections),
                  matrix_sha256=digest(out/"metric-flat-rarita-rank.bin"),
                  exact_kernel_sha256=digest(kern_path),
                  first_witness=first_witness,
                  frame30_metric_gate=metric_h30_gate(metric_raw,metric["h_component_labels"],cl),
                  scope=("Actual strict top Rarita gamma-traceless potential readout with literal "
                         "zero degree-29 metric at p=0. Not a curvature or Ward/gauge survivor."))
    (out/"stage.json").write_text(json.dumps(result, indent=2, sort_keys=True)+"\n")


if __name__=="__main__":
    main()
