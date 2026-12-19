#!/usr/bin/env python3
"""Independent two-row theta-cubic defect minor for the W320 p=0 seeds."""

from __future__ import annotations

import hashlib
import itertools
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT=Path(__file__).resolve().parents[2]
DIR=ROOT/"results/direct_splitting_fourform330_d1_20261031"
LOW=DIR/"null320_lowtype.json"
PRIMARY=DIR/"p_lift320.json"
GAMMA=ROOT/"results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
SCREEN=ROOT/"results/direct_splitting_grade14_h_screen_join_20261031/receipt.json"
OUT=DIR/"p_lift320_independent_audit.json"


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def parity(seq):
    return -1 if sum(seq[i]>seq[j] for i in range(len(seq)) for j in range(i+1,len(seq)))&1 else 1


def main():
    low=json.loads(LOW.read_text()); primary=json.loads(PRIMARY.read_text())
    raw=GAMMA.read_bytes();assert raw[:8]==b"SQPGATE1"
    g=np.array(struct.unpack_from("<11264h",raw,72),dtype=np.int64).reshape(11,32,32)
    c=np.zeros((32,32),dtype=np.int64)
    for i in range(32):c[i,31-i]=-1 if (i&21).bit_count()&1 else 1
    screen=json.loads(SCREEN.read_text())["physical_to_canonical_screen"]
    h=[sum(complex(*phase)*g[int(axis)] for axis,phase in row.items()) for row in screen]
    gam=[g[1]+g[6],g[1]-g[6]]+h
    eta=[1,-1]+[1]*9
    dual=[c@x@(-c) for x in gam]
    G=c@g[1]
    eye=np.eye(32,dtype=np.int64)
    assert np.array_equal(G.T,G)
    # Build only the four channel species used by the two exact theta^2
    # kernel vectors. This avoids adopting the producer's ten-channel ABI.
    kind=[defaultdict(lambda:np.zeros((32,32),dtype=complex)) for _ in range(4)]
    for i,j in itertools.combinations(range(9),2):
        ext=(0,1,2+i,2+j)
        H=h[i]@h[j]
        kind[0][ext] += -(-c)@(c@(2*g[1]@g[6]-eye)@H)@c
    for i,j,k in itertools.combinations(range(9),3):
        ext0=(0,2+i,2+j,2+k)
        ext1=(1,2+i,2+j,2+k)
        H=h[i]@h[j]@h[k]
        Jr=(-c)@(c@g[6]@H)@c
        Ja=(-c)@(c@g[1]@H)@c
        kind[1][ext0]+=Jr;kind[1][ext1]+=Jr
        kind[2][ext0]+=Ja;kind[2][ext1]-=Ja
    for q in itertools.combinations(range(9),4):
        ext=tuple(2+i for i in q)
        H=eye.copy()
        for i in q:H=H@h[i]
        kind[3][ext] += 2*(-c)@(c@H)@c
    source=[]
    for coeffs in ((1,1,1,0),(-4,0,0,1)):
        d=defaultdict(lambda:np.zeros((32,32),dtype=complex))
        for weight,channel in zip(coeffs,kind):
            if weight:
                for ext,J in channel.items():d[ext]+=weight*J
        source.append({ext:J for ext,J in d.items() if np.any(J)})
    assert low["kernel_basis"]==[[0,0,1,0,1,0,1,0,0,0],
                                  [0,0,-4,0,0,0,0,0,0,1]]
    rowkeys=[(0,0,(0,1,30)),(0,16,(0,16,31))]
    values=[]
    for aout,alphaout,triple in rowkeys:
        row=[]
        for d in source:
            vec=[np.zeros(32,dtype=complex) for _ in range(11)]
            for ext,J in d.items():
                U={}
                for pos,a in enumerate(ext):
                    T=c.copy()
                    for b in ext[:pos]+ext[pos+1:]:T=T@gam[b]
                    U[a]=eta[a]*((-1)**pos)*T
                for t,rho in enumerate(triple):
                    other=triple[:t]+triple[t+1:]
                    l,r=sorted(other)
                    wedge=parity((rho,l,r))
                    if not wedge or not J[l,r]:continue
                    # D_beta's momentum term is theta^rho G_beta,rho.
                    factor=J[l,r]*wedge
                    for a,M in U.items():vec[a]+=factor*(M@G[:,rho])
            trace=sum((eta[a]*dual[a]@vec[a] for a in range(11)),np.zeros(32,dtype=complex))
            val=(11*vec[aout]-dual[aout]@trace)[alphaout]
            assert val.imag==0 and val.real==int(val.real)
            row.append(int(val.real))
        values.append(row)
    det=values[0][0]*values[1][1]-values[0][1]*values[1][0]
    assert abs(det)==abs(primary["exact_rank2_witness_if_found"][2])==16896
    assert [list(rowkeys[0][:2])+[list(rowkeys[0][2])],
            list(rowkeys[1][:2])+[list(rowkeys[1][2])]]==primary["exact_rank2_witness_if_found"][:2]
    report={"schema":"strict-fourform330-w320-p-lift-independent-audit-v1",
            "passed":True,
            "bindings":{str(x.relative_to(ROOT)):sha(x) for x in (PRIMARY,LOW,GAMMA,SCREEN)},
            "selected_projected_rows":values,"determinant":det,
            "D_p_contract":"D_beta contains theta^rho (C Gamma_v1)_(beta,rho); left exterior theta multiplication uses the ordered triple parity.",
            "scope":"Exact two-row rank-two p-linear theta-cubic defect of the two uncorrected theta-quadratic W320 seeds. A theta4 correction may cancel it; no obstruction class, generic-null solution, C_sigma, Fhat or physical head is concluded."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"receipt":str(OUT.relative_to(ROOT)),"sha256":sha(OUT),"rows":values,"determinant":det}))


if __name__=="__main__":main()
