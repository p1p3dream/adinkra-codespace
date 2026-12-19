#!/usr/bin/env python3
"""Exact ranks of the projected physical and primitive descendant bands."""

import argparse
from itertools import combinations
import hashlib
import json
from pathlib import Path
import struct

import numpy as np

from solve_descendant_prolongations import echelon


LABELS=("P0","P1","P01","W2","P0_W2","P1_W2","P01_W2")


def forms(k):
    return [sum(1<<a for a in f) for f in combinations(range(11),k)]


def parity(mask,delta):
    tag=0
    for a in range(11):
        if mask>>a & 1:
            tag^=delta[a]
    return tag


def block(gamma,tag):
    delta=[g[0][0] for g in gamma]
    lengths=[forms(k) for k in range(4)]
    indices=[{mask:i for i,mask in enumerate(f)} for f in lengths]
    spins=[[tag^parity(mask,delta) for mask in f] for f in lengths]
    ops={}
    for d,e in ((1,2),(2,3),(3,2)):
        W=(e>d)
        out=np.zeros((len(lengths[e]),len(lengths[d])),np.int64)
        for j,(mask,s) in enumerate(zip(lengths[d],spins[d])):
            for a in range(11):
                bit=1<<a
                if bool(mask&bit)==W:
                    continue
                r=indices[e][mask^bit]
                nxt,g=gamma[a][s]
                assert nxt==spins[e][r]
                sign=(-1)**((mask & (bit-1)).bit_count())
                if W and not a:
                    sign=-sign
                out[r,j]+=sign*g
        ops[d,e]=out
    identity=np.eye(len(lengths[3]),dtype=np.int64)
    WT=ops[2,3]@ops[3,2]
    W2=ops[2,3]@ops[1,2]
    eig=(0,7,16,27)
    p=[]
    for k in eig[:2]:
        M=identity.copy()
        for l in eig:
            if l!=k:
                # All operations are integer exact. Check simple l1 bounds
                # before each matrix multiplication, not only afterwards.
                b=WT-l*identity
                assert len(M)*int(abs(M).max())*int(abs(b).max()) < 2**63
                M=M@b
        assert np.array_equal(WT@M,k*M)
        p.append(M)
    for M,k in zip(p,eig):
        z=1
        for l in eig:
            if k!=l:
                z*=k-l
        assert np.array_equal(M@M,z*M)
    return lengths[3],p[0],p[1],W2


def quotient(f,t):
    f0=[m for m in f if not m&1]
    rows={m:i for i,m in enumerate(f0)}
    P=np.zeros((len(f0),len(f)),np.int64)
    for j,m in enumerate(f):
        if not m&1:
            P[rows[m],j]=1
        elif not m&2:
            P[rows[m^3],j]=-t
    return P


def matrices(clifford):
    gamma=clifford["gamma_columns"]
    assert all(s in (-1,1) for tab in gamma for _,s in tab)
    assert all(gamma[a][s][0] == s^gamma[a][0][0] for a in range(11) for s in range(32))
    assert gamma[0][0][0]==gamma[1][0][0]
    for tag in range(32):
        f,U,V,W=block(gamma,tag)
        for t in (0,1):
            Q=quotient(f,t)
            u,v,w=Q@U,Q@V,Q@W
            yield t,tag,(u,v,np.c_[u,v],w,np.c_[u,w],np.c_[v,w],np.c_[u,v,w])


def evaluate(source,gpu_output,export_only=False):
    data=json.loads(source.read_bytes())
    out=[]
    packed=bytearray()
    jobs=[]
    for t,tag,ms in matrices(data):
        ranks=[]
        for M in ms:
            if not export_only:
                R=[{int(i):int(row[i]) for i in np.flatnonzero(row)} for row in M]
                ranks.append(len(echelon(R)))
            if gpu_output:
                shape=M.shape
                assert int(abs(M).max())<2**31
                jobs.append((len(packed)//4,*shape))
                packed.extend(M.astype("<i4").tobytes())
        out.append({"momentum_axis1_weight":t,"xor_sector":tag,"ranks":ranks})
        if tag%8==7 and not export_only:
            print("verified sectors",tag+1,"last ranks",t,ranks,flush=True)
    receipts={}
    for t,n in enumerate(("timelike","null")):
        if export_only:
            break
        entries=[o["ranks"] for o in out if o["momentum_axis1_weight"]==t]
        z=dict(zip(LABELS,map(sum,zip(*entries))))
        assert z["P01_W2"]==3840
        z.update(P0_intersect_P1=z["P0"]+z["P1"]-z["P01"],
                 P0_intersect_W2=z["P0"]+z["W2"]-z["P0_W2"],
                 P1_intersect_W2=z["P1"]+z["W2"]-z["P1_W2"],
                 P01_intersect_W2=z["P01"]+z["W2"]-z["P01_W2"],
                 P0_mod_W2=z["P0_W2"]-z["W2"],
                 P1_mod_W2=z["P1_W2"]-z["W2"],
                 P01_mod_W2=z["P01_W2"]-z["W2"],
                 P01_cokernel_dimension=3840-z["P01"],
                 P0_p_exact_kernel_dimension=3520-z["P0"],
                 P1_p_exact_kernel_dimension=1408-z["P1"],
                 P01_p_exact_kernel_dimension=4928-z["P01"])
        receipts[n]=z
    out={
        "schema":"11d-descendant-curvature-primitive-quotient-rank-v1",
        "source_sha256":hashlib.sha256(source.read_bytes()).hexdigest(),
        "row_labels":LABELS,"sector_ranks":out,"ranks_and_intersections":receipts,
        "scope":"Descendant target fibres projected modulo p wedge. It does not establish a source realization or alter the frozen descendant."
    }
    if gpu_output:
        raw=b"FKPRMR01"+struct.pack("<2I",len(jobs),len(packed)//4)
        raw+=b"".join(struct.pack("<3I",*j) for j in jobs)+packed
        gpu_output.write_bytes(raw)
        out["gpu_payload_sha256"]=hashlib.sha256(raw).hexdigest()
        out["gpu_job_order"]="for each sector, timelike then null, and the listed rank labels"
    return out


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("clifford",type=Path)
    p.add_argument("result",type=Path)
    p.add_argument("--gpu-payload",type=Path)
    p.add_argument("--export-only",action="store_true")
    a=p.parse_args()
    if a.export_only and not a.gpu_payload:
        p.error("--export-only requires --gpu-payload")
    out=evaluate(a.clifford,a.gpu_payload,a.export_only)
    a.result.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out["ranks_and_intersections"]))
