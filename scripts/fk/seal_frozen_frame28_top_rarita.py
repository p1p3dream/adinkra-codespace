#!/usr/bin/env python3
"""Independently verify a literal H28 witness and its full staged rank minor."""

import argparse
from collections import defaultdict
from hashlib import sha256
import json
from itertools import combinations
from pathlib import Path
import struct

import numpy as np

from probe_frozen_null_next_frame_hook import exact_raw_metric_columns
from seal_corrected_77_vertex_parity import add, t_gamma, w_metric
from stage_frozen_frame28_top_rarita import ALL, raw_h_bases, pack_rank


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def independent_column(cl, metric, wire, indices, rest):
    g, ci = cl["gamma_columns"], cl["C_inverse_columns"]
    raw_vector = defaultdict(dict)
    basis_h = raw_h_bases(cl)
    basis_metric = list(exact_raw_metric_columns(cl, metric))

    def insert(label, word):
        if (word>>label)&1:
            return word, 0
        return word | (1<<label), (-1)**((word>>(label+1)).bit_count())

    check_h = {}
    for i, factor in indices.items():
        for v,s,value in basis_h[i]:
            add(raw_vector[v],s,factor*value)
        for (a, row), coefficient in basis_metric[i].items():
            word, sign = insert(a, rest)
            if sign:
                add(check_h, (row,word), factor*sign*coefficient)
    assert not check_h

    def gc(mask, s):
        j, u = ci[s]
        coef = -u
        for a in reversed(range(11)):
            if (mask>>a)&1:
                j, sign = g[a][j]
                coef *= sign*(-1 if a==0 else 1)
        return j, coef

    da3 = {}
    for m, kind, k, l, v, axis, coefficient in struct.iter_unpack("<7i", wire[12:]):
        if kind != 0 or v not in raw_vector:
            continue
        for s, raw_coeff in raw_vector[v].items():
            f, c = gc(l,s)
            fword, a0 = insert(f,rest)
            if not a0:
                continue
            for e in range(32):
                eword, a1 = insert(e,fword)
                if not a1:
                    continue
                d, q = gc(k,e)
                dword, a2 = insert(d,eword)
                if not a2:
                    continue
                label = (ALL^dword).bit_length()-1
                done, a3 = insert(label,dword)
                assert done == ALL and a3
                a, charge = ci[label]
                add(da3,(m,a),2*coefficient*raw_coeff*c*q*charge*a0*a1*a2*a3)
    unnormalized = t_gamma(g, t_gamma(g, da3))
    puretrace = w_metric(g, t_gamma(g, unnormalized))
    proj = {}
    for key, val in unnormalized.items():
        add(proj,key,11*val)
    for key, val in puretrace.items():
        add(proj,key,-val)
    assert not t_gamma(g,proj)
    return {32*(m.bit_length()-1)+s: x for (m,s), x in proj.items()}


def exact_minor(a, prime):
    b = a.astype(np.int64)%prime
    order = list(range(b.shape[0]))
    columns = []
    row = 0
    for col in range(b.shape[1]):
        pivot_rows = np.flatnonzero(b[row:,col])
        if not len(pivot_rows):
            continue
        h = row+int(pivot_rows[0])
        b[[row,h],col:] = b[[h,row],col:]
        order[row],order[h] = order[h],order[row]
        factors = b[row+1:,col]*pow(int(b[row,col]),-1,prime)%prime
        b[row+1:,col:] = (b[row+1:,col:] - factors[:,None]*b[row,col:])%prime
        columns.append(col)
        row += 1
        if row == b.shape[0]:
            break
    # Read back the chosen original cells, not the eliminated matrix.
    minor = a[np.ix_(order[:row],columns)].astype(np.int64)%prime
    det = 1
    for i in range(row):
        pivot = int(minor[i,i])
        assert pivot
        det = det*pivot%prime
        fac = minor[i+1:,i]*pow(pivot,-1,prime)%prime
        minor[i+1:,i:] = (minor[i+1:,i:]-fac[:,None]*minor[i,i:])%prime
    assert det
    return dict(prime=prime,rank=row,determinant=det,rows=order[:row],columns=columns)


def lorentz_step(col, gamma, i, j):
    out = {}
    eta = [-1] + [1]*10
    for idx, val in enumerate(col):
        if not val:
            continue
        v, s = divmod(idx,32)
        t, a = gamma[j][s]
        u, b = gamma[i][t]
        add(out,32*v+u,int(val)*a*b)
        if v == j:
            add(out,32*i+s,2*eta[j]*int(val))
        elif v == i:
            add(out,32*j+s,-2*eta[i]*int(val))
    assert not t_gamma(gamma,{(1<<(k//32),k%32):v for k,v in out.items()})
    return out


def stage_lie_closure(a, rank, gamma, out):
    assert rank["rank"] == 319
    ids = rank["columns"]
    original = a[:,ids]
    for start in range(0,len(ids),8):
        trial = [(col,i,j,lorentz_step(a[:,col],gamma,i,j))
                 for col in ids[start:start+8] for i,j in combinations(range(11),2)]
        b = np.array([[data.get(k,0) for k in range(a.shape[0])]
                      for _,_,_,data in trial],dtype=np.int64).T
        res = exact_minor(np.column_stack((original,b)),rank["prime"])
        if res["rank"] > 319:
            assert res["rank"]==320
            q, = [j-319 for j in res["columns"] if j>=319]
            src,i,j,output = trial[q]
            all_cols = [{k:int(x) for k,x in enumerate(original[:,c]) if x}
                        for c in range(319)] + [output]
            pack_rank(out/"lorentz-completion-rank.bin",[all_cols])
            one_step = exact_minor(np.column_stack((original,b[:,q])),rank["prime"])
            assert one_step["rank"]==320
            return dict(source_staged_column=src, generator_axes=[i,j],
                        action_normalization="Gamma^i Gamma^j on spinors; doubled vector action",
                        gpu_input_sha256=digest(out/"lorentz-completion-rank.bin"),
                        exact_minor=one_step)
    raise RuntimeError("no tested Lorentz direction extended the rank-319 minor")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--lie-complete", action="store_true")
    args = p.parse_args()
    root, out = args.root,args.out
    stage = json.loads((out/"stage.json").read_bytes())
    rank_path = out/"metric-flat-rarita-rank.bin"
    kern_path = out/"exact-metric-nullspaces.json"
    assert digest(rank_path) == stage["matrix_sha256"]
    assert digest(kern_path) == stage["exact_kernel_sha256"]
    gpu_hashes=(out/"gpu-input.sha256").read_text().splitlines()
    assert gpu_hashes[0].split()[0] == stage["matrix_sha256"]
    kernel=Path(__file__).resolve().parents[2]/"cuda/fk_primitive_batched_rank.cu"
    assert gpu_hashes[1].split()[0] == digest(kernel)
    n, = struct.unpack_from("<I",rank_path.read_bytes(),8)
    assert n==1
    offset,rows,cols=struct.unpack_from("<III",rank_path.read_bytes(),16)
    assert offset==0 and rows==352 and cols==stage["certified_source_kernel_columns"]
    a=np.frombuffer(rank_path.read_bytes(),dtype="<i4",offset=28).reshape(rows,cols)
    primes=(1073741719,1073741723,1073741783)
    gpu=[tuple(map(int,row.split())) for row in (out/"ranks.txt").read_text().splitlines()]
    assert tuple(p for p,_ in gpu)==primes
    assert len({r for _,r in gpu})==1
    cert=exact_minor(a,primes[-1])
    assert cert["rank"]==gpu[-1][1]
    base=root/"physical-fk-pure-primitive-source-20261119"
    paths=dict(clifford=base/"null-clifford-section-complete-fixture.json",
               plan=base/"strict-A3-formal-plan.bin",metric=base/"null-metric-clifford-fixture.json")
    for k,path in paths.items():
        assert digest(path)==stage["input_sha256"][k]
    cl=json.loads(paths["clifford"].read_bytes())
    metric=json.loads(paths["metric"].read_bytes())
    w=stage["first_witness"]
    ix=w["relation"]+sum(r["exact_kernel_dimension"] for r in stage["packets"][:w["packet"]])
    rest=int(stage["packets"][w["packet"]]["degree_28_input_mask"],16)
    actual=independent_column(cl,metric,paths["plan"].read_bytes(),
                              {int(k):v for k,v in w["integral_source"].items()},rest)
    assert actual=={i:int(v) for i,v in enumerate(a[:,ix]) if v}
    assert actual[w["row"]]==w["unscaled_projector_coefficient"]
    assert stage["frame30_metric_gate"]["exact_metric_h31_tracefree_rank"]==2080
    lorentz=stage_lie_closure(a,cert,cl["gamma_columns"],out) if args.lie_complete else None
    if lorentz and (out/"lorentz-completion-ranks.txt").exists():
        log=out/"lorentz-completion-ranks.txt"
        transported_ranks=[list(map(int,line.split())) for line in log.read_text().splitlines()]
        assert transported_ranks==[[p,320] for p in primes]
        assert lorentz["gpu_input_sha256"]==(out/"lorentz-completion.sha256").read_text().split()[0]
        lorentz["gpu_rank_replayed"]=transported_ranks
        lorentz["gpu_rank_log_sha256"]=digest(log)
    (out/"sealed.json").write_text(json.dumps(dict(
        schema="11d-frozen-frame28-zero-order-rarita-and-frame30-metric-gates-v1",
        stage_sha256=digest(out/"stage.json"),matrix_sha256=digest(rank_path),
        cuda_rank_log_sha256=digest(out/"ranks.txt"),exact_minor=cert,gpu_ranks=gpu,
        independent_metric_flat_witness_cell_count=352,
        independent_metric_flat_witness_nonzero_cells=len(actual),
        lorentz_completion=lorentz,
        exact_full_gamma_tracefree_image_rank=320,
        exact_full_gamma_tracefree_image_reason=(
            "rank lower bound meets the 320 ceiling" if cert["rank"]==320 else
            "full kernel and readout are Spin(11)-equivariant; the measured nonzero image spans the irreducible 320 under transport"),
        frame30_h31_tracefree_metric_rank=2080,
        scope=("Zeroth-momentum symbols only, with literal h29 exactly zero and the fixed "
               "extraction. Does not establish nonzero curvature or lift any ordinary matter gauge.")
    ),sort_keys=True,indent=2)+"\n")
    print("GPU rank and independent determinant",cert["rank"],cert["determinant"])


if __name__=="__main__":
    main()
