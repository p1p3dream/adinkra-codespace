#!/usr/bin/env python3
"""Independent ten-channel Spin9-scalar p=0 projected-D rank replay."""

from __future__ import annotations

import hashlib
import itertools
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

from p06_grade14_partial11_independent_audit import exact_kernel

ROOT = Path(__file__).resolve().parents[2]
DIR = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PRIMARY = DIR / "null320_lowtype.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
SCREEN = ROOT / "results/direct_splitting_grade14_h_screen_join_20261031/receipt.json"
OUT = DIR / "null320_lowtype_independent_audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p = json.loads(PRIMARY.read_text())
    raw = GAMMA.read_bytes()
    assert raw[:8] == b"SQPGATE1"
    g = np.array(struct.unpack_from("<11264h", raw, 72), dtype=np.int64).reshape(11,32,32)
    c = np.zeros((32,32), dtype=np.int64)
    for a in range(32):
        c[a,31-a] = -1 if (a & 21).bit_count() & 1 else 1
    screen = json.loads(SCREEN.read_text())["physical_to_canonical_screen"]
    h = [sum(complex(*phase)*g[int(axis)] for axis,phase in row.items()) for row in screen]
    gamma = [g[1]+g[6], g[1]-g[6]] + h
    eta = [1,-1]+[1]*9
    dual = [c@x@(-c) for x in gamma]
    eye = np.eye(32, dtype=np.int64)
    assert np.array_equal(c@c,-eye)
    for a,b in itertools.product(range(11),repeat=2):
        assert np.array_equal(gamma[a]@gamma[b]+gamma[b]@gamma[a],
                              (2*eta[a]*eye if a==b else np.zeros((32,32))))
    # The null-plane vector slots are e_+=p+n and e_-=p-n. The external
    # basis vectors are expanded directly in that plane, not inferred
    # from a precomputed source table.
    external = []
    jet = []
    names = []
    for kind in range(3):
        terms = []
        for i,j in itertools.combinations(range(9),2):
            H=h[i]@h[j]
            mon=(0,1,2+i,2+j)
            M=(c@g[1]@H,c@g[6]@H,c@(2*g[1]@g[6]-eye)@H)[kind]
            terms.append((mon,-1,(-c)@M@c))
        external.append(terms)
        names.append(f"36-{kind}")
    for plane in (0,1):
        for kind in range(3):
            terms=[]
            for i,j,k in itertools.combinations(range(9),3):
                H=h[i]@h[j]@h[k]
                M=(c@g[1]@H,c@g[6]@H,c@H)[kind]
                J=(-c)@M@c
                terms.append(((0,2+i,2+j,2+k),1,J))
                terms.append(((1,2+i,2+j,2+k),(1 if plane==0 else -1),J))
            external.append(terms)
            names.append(f"84-{plane}-{kind}")
    terms=[]
    for q in itertools.combinations(range(9),4):
        H=eye.copy()
        for i in q:H=H@h[i]
        terms.append((tuple(2+i for i in q),2,(-c)@(c@H)@c))
    external.append(terms)
    names.append("126")
    assert len(external)==10
    assert [len(x) for x in external]==[36]*3+[168]*6+[126]
    residuals=[]; L=[]
    zero=np.zeros((32,32),dtype=complex)
    for terms in external:
        U=[zero.copy() for _ in range(11)]
        scalar=0j
        for ext,factor,J in terms:
            assert np.array_equal(J.T,-J)
            B=c.copy()
            for a in ext:B=B@gamma[a]
            scalar += factor*sum(B[i,j]*J[i,j] for i in range(32) for j in range(i+1,32))
            for position,a in enumerate(ext):
                B3=c.copy()
                for b in ext[:position]+ext[position+1:]:B3=B3@gamma[b]
                U[a] += factor*eta[a]*((-1)**position)*(B3@J)
        trace=sum((eta[a]*dual[a]@U[a] for a in range(11)),zero.copy())
        P=[11*U[a]-dual[a]@trace for a in range(11)]
        assert not np.any(sum((eta[a]*dual[a]@P[a] for a in range(11)),zero.copy()))
        residuals.append(P)
        assert scalar.imag==0 and int(scalar.real)==scalar.real
        L.append(int(scalar.real))
    assert L==[x[0] for x in p["L330_values"]]
    supports=[int(sum(np.count_nonzero(x) for x in col)) for col in residuals]
    assert supports==p["residual_support"]
    rows=[]
    for a,i,j in itertools.product(range(11),range(32),range(32)):
        real=[int(x[a][i,j].real) for x in residuals]
        imag=[int(x[a][i,j].imag) for x in residuals]
        for v in (real,imag):
            if any(v):rows.append(v)
    rank, kernel=exact_kernel(rows,10)
    assert rank==p["exact_rank"]==8 and len(kernel)==p["kernel_dimension"]==2
    assert kernel==p["kernel_basis"]
    assert [[sum(v[j]*L[j] for j in range(10)),0] for v in kernel]==p["kernel_L330_values"]
    assert len(rows)==p["coordinate_rows"]==704
    report={
        "schema":"strict-fourform330-d1-320-null-lowtype-independent-audit-v1",
        "passed":True,
        "bindings":{str(x.relative_to(ROOT)):sha(x) for x in (PRIMARY,GAMMA,SCREEN)},
        "representation_multiplicity_argument":"Lambda2(S16+S16) contains two Lambda2(S16)=2(36+84), plus S16 tensor S16=1+9+36+84+126. External Lambda4(V11) under Spin9 is 36+84p+84n+126, so scalar channels are 3+3+3+1=10.",
        "channel_order":names,
        "residual_supports":supports,
        "exact_rank":rank,"kernel_basis":kernel,
        "kernel_L330_values":p["kernel_L330_values"],
        "coordinate_rows":len(rows),
        "scope":"Independent p=0 theta-quadratic projected-W320 low-type source and rank replay. It solves the theta-linear first-D equation only; the theta-cubic p term, generic-null lift, C_sigma, Fhat and physical head remain untested.",
    }
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"receipt":str(OUT.relative_to(ROOT)),"sha256":sha(OUT),
                      "rank":rank,"kernel_L":p["kernel_L330_values"]}))


if __name__=="__main__":main()
