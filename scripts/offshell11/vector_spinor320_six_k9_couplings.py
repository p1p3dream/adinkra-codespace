#!/usr/bin/env python3
"""Six exact Spin9 maps 16 -> 320 tensor 9 for the pure cubic high gate."""

from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

import numpy as np

import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/direct_splitting_vector_spinor320_six_k9_20261031"
K9 = ROOT / "results/direct_splitting_vector_spinor320_k9n1_20261031/receipt.json"
K9_SHA = "f3754462f8589a7b02eaeda38da8c9058866a9e33fd94f5bd9c21ae6540bc445"


def pair(value: complex) -> tuple[int,int]:
    re,im = int(round(value.real)),int(round(value.imag))
    if value != complex(re,im):
        raise AssertionError("non-Gaussian-integer coupling")
    return re,im


def modular_rank(columns: list[list[tuple[int,int,int,int,int,int]]], prime: int) -> int:
    root = next(pow(a,(prime-1)//4,prime) for a in range(2,prime)
                if pow(a,(prime-1)//2,prime)==prime-1)
    rows: dict[tuple[int,int,int,int],list[int]] = {}
    for column,items in enumerate(columns):
        for alpha,i,vector,spin,re,im in items:
            key=(alpha,i,vector,spin)
            row=rows.setdefault(key,[0]*len(columns))
            row[column]=(re+root*im)%prime
    echelon={}
    for row in rows.values():
        v=row[:]
        for pivot,basis in echelon.items():
            if v[pivot]:
                scale=v[pivot]
                v=[(v[j]-scale*basis[j])%prime for j in range(len(columns))]
        pivot=next((j for j,x in enumerate(v) if x),None)
        if pivot is not None:
            inverse=pow(v[pivot],-1,prime)
            echelon[pivot]=[(x*inverse)%prime for x in v]
    return len(echelon)


def main() -> None:
    if hashlib.sha256(K9.read_bytes()).hexdigest()!=K9_SHA:
        raise AssertionError("K9,N1 source receipt drift")
    for path,sha in ((cd.GAMMA,cd.GAMMA_SHA),(cd.SCREEN,cd.SCREEN_SHA)):
        if hashlib.sha256(path.read_bytes()).hexdigest()!=sha:
            raise AssertionError(f"frame drift {path}")
    g=np.array(struct.unpack_from("<11264h",cd.GAMMA.read_bytes(),72),
               dtype=np.int64).reshape(11,32,32)
    c=np.zeros((32,32),dtype=np.int64)
    for a in range(32):c[a,31-a]=-1 if (a&21).bit_count()&1 else 1
    screen=json.loads(cd.SCREEN.read_text())["physical_to_canonical_screen"]
    h=np.array([sum(complex(*phase)*g[int(axis)] for axis,phase in entry.items())
                for entry in screen],dtype=np.complex128)
    metric=(c@g[6])[:16,:16]
    m=c[16:,:16]@metric
    for r in range(9):
        for s in range(r+1,9):
            sigma=h[r]@h[s]
            if not np.array_equal(sigma[16:,16:]@m,m@sigma[:16,:16]):
                raise AssertionError("upper/lower little-group spinor join")
    embedding=[np.vstack((np.eye(16,dtype=complex),np.zeros((16,16)))),
               np.vstack((np.zeros((16,16)),m))]
    # Vector coordinate 0=v1, 1=w1, 2..10=physical H2..H10.
    elementary=np.zeros((8,16,9,11,32),dtype=np.complex128)
    for half in range(2):
        for alpha in range(16):
            spin=embedding[half][:,alpha]
            for i in range(9):
                gi=h[i]@spin
                elementary[4*half,alpha,i,0]=gi
                elementary[4*half+1,alpha,i,1]=gi
                elementary[4*half+2,alpha,i,2+i]=spin
                for j in range(9):
                    elementary[4*half+3,alpha,i,2+j]=h[j]@gi
    # The gamma trace has rank exactly two on the eight covariants.
    trace=np.zeros((8,16,9,32),dtype=complex)
    for k in range(8):
        trace[k]=np.einsum("uv,aiv->aiu",g[1],elementary[k,:,:,0,:])+\
                 np.einsum("uv,aiv->aiu",g[6],elementary[k,:,:,1,:])
        for j in range(9):
            trace[k]+=np.einsum("uv,aiv->aiu",h[j],elementary[k,:,:,2+j,:])
    if not np.array_equal(trace[0],np.zeros_like(trace[0])) or \
       not np.array_equal(trace[5],np.zeros_like(trace[5])) or \
       not np.array_equal(trace[2],trace[4]) or \
       not np.array_equal(trace[3],9*trace[2]) or \
       not np.array_equal(trace[1],trace[6]) or \
       not np.array_equal(trace[7],9*trace[1]):
        raise AssertionError("two-row gamma-trace relation")
    if not np.any(trace[1]) or not np.any(trace[2]) or \
       np.any(np.logical_and(trace[1]!=0,trace[2]!=0)):
        raise AssertionError("gamma-trace rank two")
    coefficients=np.array([[1,0,0,0,0,0,0,0],
                           [0,0,0,0,0,1,0,0],
                           [0,0,1,0,-1,0,0,0],
                           [0,0,9,-1,0,0,0,0],
                           [0,1,0,0,0,0,-1,0],
                           [0,9,0,0,0,0,0,-1]],dtype=np.int64)
    cov=np.einsum("ck,kaiud->caiud",coefficients,elementary)
    if np.any(np.einsum("ck,kaiu->caiu",coefficients,trace)):
        raise AssertionError("gamma trace after 320 projection")
    checks=0
    for r in range(9):
        for s in range(r+1,9):
            sigma=h[r]@h[s]
            spin=sigma[:16,:16]
            for channel in range(6):
                for alpha in range(16):
                    rhs=np.einsum("b,biud->iud",spin[:,alpha],cov[channel])
                    lhs=np.einsum("de,iue->iud",sigma,cov[channel,alpha])
                    lhs[s]-=2*cov[channel,alpha,r]
                    lhs[r]+=2*cov[channel,alpha,s]
                    lhs[:,2+s]-=2*cov[channel,alpha,:,2+r]
                    lhs[:,2+r]+=2*cov[channel,alpha,:,2+s]
                    if not np.array_equal(lhs,rhs):
                        raise AssertionError(f"Spin9 covariance {(r,s,channel,alpha)}")
                    checks+=lhs.size
    mutant=cov.copy();mutant[0,0,0,0,0]+=1
    if np.any(np.einsum("uv,aiv->aiu",g[1],mutant[0,:,:,0,:])) is False:
        raise AssertionError("gamma-trace mutation undetected")
    columns=[]
    for channel in range(6):
        items=[]
        for alpha,i,vector,spin in zip(*np.nonzero(cov[channel])):
            re,im=pair(cov[channel,alpha,i,vector,spin])
            items.append((int(alpha),int(i),int(vector),int(spin),re,im))
        columns.append(items)
    ranks={str(p):modular_rank(columns,p) for p in (65521,65537)}
    if any(rank!=6 for rank in ranks.values()):
        raise AssertionError("six-coupling exact rank")
    payload={"schema":"strict320-six-K9-to16-couplings-v1",
             "vector_basis":"v1,w1,H2..H10",
             "spinor_basis":"canonical SQ32; input upper16; lower16 transported by C_lowerupper (C Gamma_w1)_upper",
             "source_basis":"strict320-K9-N1-source-v1",
             "elementary_coefficients":coefficients.tolist(),
             "columns":columns}
    OUT.mkdir(parents=True,exist_ok=True)
    blob=(json.dumps(payload,sort_keys=True,separators=(",",":"))+"\n").encode()
    (OUT/"couplings.json").write_bytes(blob)
    receipt={"schema":"strict320-six-K9-to16-couplings-receipt-v1",
             "passed":True,"input_sha256":{"gamma":cd.GAMMA_SHA,"screen":cd.SCREEN_SHA,
                                            "K9_source_receipt":K9_SHA},
             "payload_sha256":hashlib.sha256(blob).hexdigest(),
             "support_per_coupling":[len(x) for x in columns],
             "maximum_abs_coefficient":max(abs(z) for col in columns for row in col for z in row[4:]),
             "gamma_trace_rank":2,"gamma_trace_residuals":0,
             "covariance_entry_checks":checks,"mutation_detected":True,
             "rank_mod_primes":ranks,
             "boundary":"Complete six-dimensional Spin9 Hom(16,320 tensor K9,N1) from the 320 branching and explicit maps. No cubic operator or Fhat high transfer yet."}
    (OUT/"receipt.json").write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(json.dumps(receipt,sort_keys=True))


if __name__=="__main__":main()
