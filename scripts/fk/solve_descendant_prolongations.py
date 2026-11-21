#!/usr/bin/env python3
"""Exact first and second Clifford prolongations of the fixed descendant."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path

import numpy as np

PRIME = 1073741783


def add(row, k, x):
    if not x:
        return
    y = row.get(k, 0) + x
    if y:
        row[k] = y
    else:
        row.pop(k, None)


def axpy(row, other, c):
    for k, v in other.items():
        add(row, k, c*v)


def echelon(rows):
    pivots = {}
    for row in rows:
        row = dict(row)
        while row:
            j = min(row)
            if j not in pivots:
                s = Q(1, row[j])
                pivots[j] = {k: s*x for k, x in row.items()}
                break
            axpy(row, pivots[j], -row[j])
    return pivots


def kernel_maps(pivots, n):
    free = [j for j in range(n) if j not in pivots]
    x = [{j: Q(1)} if j not in pivots else {} for j in range(n)]
    for j in sorted(pivots, reverse=True):
        for k, value in pivots[j].items():
            if k > j:
                axpy(x[j], x[k], -value)
    return free, x


def residue(x, prime=PRIME):
    x = Q(x)
    return x.numerator * pow(x.denominator, -1, prime) % prime


def dense_minor_value(rows, selected_rows, columns, prime=PRIME):
    matrix = np.array([[residue(rows[i].get(j, 0), prime) for j in columns]
                       for i in selected_rows], dtype=np.int64)
    det = 1
    for j in range(len(columns)):
        candidates = np.flatnonzero(matrix[j:, j])
        if not len(candidates):
            return 0
        k = j + int(candidates[0])
        if k != j:
            matrix[[k,j],j:] = matrix[[j,k],j:]
            det = -det
        pivot = int(matrix[j,j])
        det = det*pivot % prime
        scale = (matrix[j+1:,j] * pow(pivot,-1,prime)) % prime
        matrix[j+1:,j+1:] = (matrix[j+1:,j+1:] - scale[:,None]*matrix[j,j+1:]) % prime
    return det % prime


def minor(rows, columns):
    selected = []
    pivot_rows = {}
    cols = set(columns)
    for i, source in enumerate(rows):
        row = {j:residue(v) for j,v in source.items() if j in cols}
        row = {j:v for j,v in row.items() if v}
        while row:
            j = min(row)
            if j not in pivot_rows:
                s = pow(row[j],-1,PRIME)
                pivot_rows[j] = {k:v*s % PRIME for k,v in row.items()}
                selected.append(i)
                break
            s = row[j]
            for k,v in pivot_rows[j].items():
                r = (row.get(k,0)-s*v) % PRIME
                if r:
                    row[k] = r
                else:
                    row.pop(k,None)
        if len(selected) == len(columns):
            break
    assert len(selected) == len(columns)
    value = dense_minor_value(rows,selected,columns)
    assert value
    return {"rows":selected,"columns":columns,"prime":PRIME,"determinant":value}


def shifts(data):
    gx = data["gamma_xor"]
    vectors = [gx[m.bit_length()-1] for m in data["vectors"]]
    forms = []
    for m in data["forms"]:
        form = 0
        for a in range(11):
            if m & 1 << a:
                form ^= gx[a]
        forms.append(form)
    B = data["translation_i_coefficient"]
    bx = next(a ^ j for a, row in enumerate(B) for j,v in enumerate(row) if v)
    for a in range(32):
        assert list(j for j,v in enumerate(B[a]) if v) in ([],[a ^ bx])
    return vectors, forms, B, bx


def first_equations(data, sector):
    vectors, forms, B, bx = shifts(data)
    w = data["w2"]
    af = [i for i, h in enumerate(forms) if h ^ bx == sector]
    nb = 320
    rhs = {i: nb+j for j,i in enumerate(af)}
    rows = []
    for i, h in enumerate(forms):
        for a in range(32):
            b = a ^ h ^ sector
            if b < a:
                continue
            row = {}
            for d, spinor in ((a,b), (b,a)):
                for k,c in w[i][spinor]:
                    mu,s = divmod(k,32)
                    assert d ^ s ^ vectors[mu] == sector
                    add(row, mu*32+d, c)
            if B[a][b]:
                add(row,rhs[i],-B[a][b])
            rows.append(row)
    return af, rows


def first(data, sector, certificates=False):
    af, rows = first_equations(data, sector)
    nb = 320
    pivots = echelon(rows)
    n = nb+len(af)
    free, maps = kernel_maps(pivots, n)
    for row in rows:
        residual = {}
        for j,c in row.items():
            axpy(residual, maps[j], c)
        assert not residual
    kn = [j for j in free if j < nb]
    ar = [af[j-nb] for j in free if j >= nb]
    kn_index = {k:j for j,k in enumerate(kn)}
    info = {
        "rows":len(rows), "rank":len(pivots), "A3":af, "kernel_dimension":len(kn),
        "A3_free":ar,
        "A3_map":[{af[j-nb]:x for j,x in row.items()} for row in maps[nb:]],
        "N":[{kn_index[j]:x for j,x in row.items() if j<nb} for row in maps[:nb]],
        "L":[{af[j-nb]:x for j,x in row.items() if j>=nb} for row in maps[:nb]],
    }
    if certificates:
        info["pivot_minor"] = minor(rows, sorted(pivots))
        info["free_D_psi_columns"] = kn
    return info


def second_equations(data, first_blocks, tau):
    vectors, _, B, bx = shifts(data)
    w = data["w2"]
    offsets = []
    nv = 0
    for a in range(32):
        offsets.append(nv)
        nv += first_blocks[tau^a]["kernel_dimension"]
    rows = []
    for a in range(32):
        for b in range(a,32):
            for mu in range(10):
                gamma = tau ^ a ^ b ^ vectors[mu]
                row = {}
                for d,f in ((a,b),(b,a)):
                    sigma = tau ^ d
                    block = first_blocks[sigma]
                    k = mu*32+f
                    for j,c in block["N"][k].items():
                        add(row,offsets[d]+j,c)
                    for form,c in block["L"][k].items():
                        for l,v in w[form][d]:
                            nu,s = divmod(l,32)
                            assert s ^ vectors[nu] == tau ^ bx
                            add(row,nv+nu,c*v)
                add(row,nv+mu,-B[a][b])
                rows.append(row)
    # If the first prolongation already constrains A, differentiating those
    # exact value constraints gives extra equations on the retained psi.
    for a in range(32):
        block = first_blocks[tau ^ a]
        for i, form in enumerate(block["A3"]):
            image = block["A3_map"][i]
            if image == {form: Q(1)}:
                continue
            row = {}
            for l,v in w[form][a]:
                nu,s = divmod(l,32)
                assert s ^ vectors[nu] == tau ^ bx
                add(row,nv+nu,v)
            for form2,c in image.items():
                for l,v in w[form2][a]:
                    nu,s = divmod(l,32)
                    assert s ^ vectors[nu] == tau ^ bx
                    add(row,nv+nu,-c*v)
            rows.append(row)
    return nv, rows


def second(data, first_blocks, tau, certificates=False):
    nv, rows = second_equations(data, first_blocks, tau)
    pivots=echelon(rows)
    rank_v=sum(j<nv for j in pivots)
    d=10-(len(pivots)-rank_v)
    # Verify all coordinatewise polarizations of the resulting kernel.
    free, maps=kernel_maps(pivots,nv+10)
    for row in rows:
        residual={}
        for j,c in row.items():
            axpy(residual,maps[j],c)
        assert not residual
    target_map=echelon(maps[nv:])
    assert len(target_map)==d
    info = {"rows":len(rows), "auxiliary_columns":nv, "rank_auxiliary":rank_v,
            "rank_full":len(pivots), "psi_image_dimension":d,
            "psi_kernel_coordinate_maps":[[[j,v.numerator,v.denominator] for j,v in sorted(row.items())]
                                          for row in maps[nv:]]}
    if certificates:
        info["pivot_minor"] = minor(rows, sorted(pivots))
    return info


def star_first(arg):
    return first(*arg)


def star_second(arg):
    return second(*arg)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("fixture", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--one-second-sector", type=int)
    p.add_argument("--certificates", type=Path)
    a=p.parse_args()
    raw=a.fixture.read_bytes()
    data=json.loads(raw)
    assert data["schema"]=="11d-unchanged-fourform-descendant-pbw-fixture-v1"
    with ProcessPoolExecutor(max_workers=a.jobs) as pool:
        f=list(pool.map(star_first, ((data,x,a.certificates is not None) for x in range(32))))
        print("first: verified 32 rational blocks and all their lift/kernel entries",
              [m["kernel_dimension"] for m in f], flush=True)
        targets=list(range(32)) if a.one_second_sector is None else [a.one_second_sector]
        s=[]
        for i,m in zip(targets, pool.map(star_second, ((data,f,x,a.certificates is not None) for x in targets))):
            s.append(m)
            print(f"second sector {i}: {m}", flush=True)
    summary={"schema":"11d-unchanged-descendant-prolongations-v1",
             "fixture_sha256":hashlib.sha256(raw).hexdigest(),
             "first":[{k:v for k,v in m.items() if k not in ("N","L","A3_map","pivot_minor")} for m in f],
             "first_A3_allowed_dimension":sum(len(m["A3_free"]) for m in f),
             "second_sectors":targets,"second":[{k:v for k,v in m.items() if k != "pivot_minor"} for m in s],
             "psi_allowed_dimension_on_tested_sectors":sum(x["psi_image_dimension"] for x in s),
             "psi_complete_sector_coverage":len(targets)==32}
    a.output.write_text(json.dumps(summary,indent=2)+"\n")
    if a.certificates is not None:
        def encode(block):
            result = dict(block)
            for key in ("N","L","A3_map"):
                result[key] = [[[i,v.numerator,v.denominator] for i,v in sorted(row.items())]
                               for row in block[key]]
            return result
        a.certificates.write_text(json.dumps({
            "schema":"11d-unchanged-descendant-rational-maps-and-minors-v1",
            "fixture_sha256":summary["fixture_sha256"],"first":[encode(block) for block in f],
            "second_sectors":targets,"second":s,
        },separators=(",",":"))+"\n")


if __name__=="__main__":
    main()
