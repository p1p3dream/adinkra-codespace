#!/usr/bin/env python3
"""Check exact curvature ranks and candidate lines on the certified gauge lift."""
import argparse
from fractions import Fraction
import hashlib
import json
from math import gcd, lcm
from pathlib import Path
import struct

from stage_certified_gauge_curvature_replay import packed_gamma, raw_certified_gauge
from verify_hook_gaussian_minor import determinant

NAMES = ("weight2_gravitino", "weight5_fourform", "weight5_spatial_fourform")
ROWS = {"weight2_gravitino": 3728384, "weight5_fourform": 1945482,
        "weight5_spatial_fourform": 1945482}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def exact_kernel(matrix):
    a = [[Fraction(v) for v in row] for row in matrix]
    n = len(a)
    pivots = []
    for j in range(n):
        k = len(pivots)
        i = next((i for i in range(k,n) if a[i][j]),None)
        if i is None:
            continue
        a[k],a[i] = a[i],a[k]
        y=a[k][j]
        a[k] = [x/y for x in a[k]]
        for i in range(n):
            if i!=k:
                y=a[i][j]
                a[i]=[u-y*v for u,v in zip(a[i],a[k])]
        pivots.append(j)
    solutions=[]
    for j in sorted(set(range(n))-set(pivots)):
        v=[Fraction(0)]*n
        v[j]=Fraction(1)
        for r,k in enumerate(pivots):
            v[k]=-a[r][j]
        scale=lcm(*(x.denominator for x in v))
        x=[int(y*scale) for y in v]
        common=gcd(*x)
        x=[y//common for y in x]
        assert all(sum(v*d for v,d in zip(row,x))==0 for row in matrix)
        solutions.append(x)
    return len(pivots),solutions


def check_chart(work, name, spec, expected_shape, scalar_diagonal):
    f=work/f"{name}.normal.txt"
    normal=f.read_bytes()
    for mode in ("replay","memcheck","racecheck","synccheck"):
        assert normal == (work/f"{name}.{mode}.txt").read_bytes()
    for mode in ("memcheck","synccheck"):
        assert "ERROR SUMMARY: 0 errors" in (work/f"{name}.{mode}.log").read_text()
    assert "0 hazards displayed (0 errors, 0 warnings)" in (work/f"{name}.racecheck.log").read_text()
    assert digest(work/f"{name}.cu") == spec["derived_source_sha256"]
    assert digest(work/f"{name}.bin") == spec["full_input_sha256"]
    lines=normal.decode().splitlines()
    fmt=lines[0].split()
    assert fmt[0]=="rows" and int(fmt[1])==ROWS[name] and fmt[2] in ("peaks","max")
    bound=list(map(int,fmt[3:]))
    assert len(bound)==expected_shape
    assert ROWS[name]*max(bound)**2<2**63
    matrix=[list(map(int,r.split())) for r in lines[1:]]
    assert len(matrix)==expected_shape and all(len(row)==expected_shape for row in matrix)
    assert all(matrix[i][j]==matrix[j][i] for i in range(expected_shape) for j in range(expected_shape))
    assert matrix[-1][-1] == scalar_diagonal
    return matrix,bound,digest(f)


def scalar_canary():
    gamma=struct.unpack("384b",packed_gamma())
    def act(a, x):
        return (1 if x>0 else -1)*gamma[a*32+abs(x)-1]
    def word(j):
        z=act(11,j+1)
        for a in [3,2,1]:
            z=act(a,z)
        return z
    def cell(z,r):
        return (1 if z>0 else -1) if r==abs(z)-1 else 0
    for lo in range(32):
        for hi in range(lo+1,32):
            val=cell(word(lo),hi)-cell(word(hi),lo)
            if val:
                return {"component":[0,1,2,3],"momentum_axis":0,"ordered_D_pair":[hi,lo],
                        "scalar_gamma_exterior_coefficient_before_fixed_scalar_normalization":val}
    raise AssertionError("three-form scalar contraction is zero")


def fixed_gravitino(lift, path):
    report=json.loads(path.read_bytes())
    assert report["gauge_lifts_sha256"]==digest(lift)
    rows=report["selected_rows"]
    p=report["prime"]
    assert p%4==3 and len(rows)==report["rank"]==report["columns"]==11
    fixed=[]
    for r in rows:
        assert r["denominator"]%p
        entry=r["gaussian_integer_numerators_by_gauge_lift"]
        fixed.append([tuple(x%p for x in entry.get(str(j),[0,0])) for j in range(11)])
    det=determinant(fixed,p)
    assert any(det)
    return {"determinant_mod_prime":det,"prime":p,"rank":11,"selected_rows_sha256":digest(path)}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("work",type=Path)
    ap.add_argument("lifts",type=Path)
    ap.add_argument("frozen_gravitino",type=Path)
    a=ap.parse_args()
    spec=json.loads((a.work/"run-spec.json").read_bytes())
    raw_data, raw_payload, scale=raw_certified_gauge(a.lifts)
    assert hashlib.sha256(raw_data).hexdigest()==spec["exact_lift_sha256"]
    assert hashlib.sha256(raw_payload).hexdigest()==spec["gauge_payload_sha256"]
    assert scale==spec["lift_scale"]
    mats={}
    receipts={}
    for name in NAMES:
        assert (a.work/f"{name}.bin").read_bytes().endswith(raw_payload)
        cols=spec[name]["columns"]
        matrix,bound,h=check_chart(a.work,name,spec[name],len(cols),704 if name==NAMES[0] else 340736)
        rank,kernel=exact_kernel(matrix)
        receipts[name]={"columns":cols,"rows_tested":ROWS[name],"peak_integer_coefficients":bound,
                        "device_exact_gram_sha256":h,"rank":rank,"kernel_integer_basis":kernel}
        mats[name]=matrix
    assert receipts[NAMES[0]]["rank"]==10
    assert spec[NAMES[1]]["columns"]==spec[NAMES[2]]["columns"]
    combined=[[a+b for a,b in zip(u,v)] for u,v in zip(mats[NAMES[1]],mats[NAMES[2]])]
    rank,kernel=exact_kernel(combined)
    assert rank==6 and kernel==[[0,0,0,0,1,0,0,0],[66,-77,-11,0,0,0,-352,864]]
    print(json.dumps({
        "schema":"11d-certified-local-gauge-alternative-curvature-replays-v1",
        "input_spec_sha256":digest(a.work/"run-spec.json"),
        "source_basis_sha256":digest(a.lifts),
        "fixed_eq25_curl":fixed_gravitino(a.lifts,a.frozen_gravitino),
        "mode_byte_parity":["normal","replay","memcheck","racecheck","synccheck"],
        "component_results":receipts,
        "joint_fourform_rank":rank,"joint_fourform_potential_kernel":kernel,
        "potential_only_kernel_column":51,
        "nonzero_fourform_scalar_source_control":scalar_canary(),
        "scope":"Constructive weight-five polynomial four-form in the fixed time rotation convention. No boost, gravitino, physical relative coefficients, or Euler spectrum claim.",
    },indent=2))


if __name__=="__main__":
    main()
