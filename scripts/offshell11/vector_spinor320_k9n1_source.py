#!/usr/bin/env python3
"""Exact unique K9,N1 source for the strict cubic 320 parent."""

from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

import numpy as np

import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/direct_splitting_vector_spinor320_k9n1_20261031"
REPS = ROOT / "results/physical_null_graviton_arrow_v1/device_report.json.bin"
REPS_SHA = "b1d12e54191faa0c362d991ee6c985a5a30cd6d07c8dc99671567452957b3378"
PHYS = ROOT / "results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin"
PHYS_SHA = "9e93baf58e60ccd9b4e2be2eab2ca722a03c770dfabacb6619056ae901ce2044"
JOIN = ROOT / "results/constrained_construction_fock256_join_v1/normal.json.bin"
JOIN_SHA = "07f9205cd5c80c85d8e1955e968f0e14715d41a747cb523487857d81e3893780"


def main() -> None:
    for path, sha in ((cd.GAMMA, cd.GAMMA_SHA), (cd.SCREEN, cd.SCREEN_SHA),
                      (REPS, REPS_SHA), (PHYS, PHYS_SHA), (JOIN, JOIN_SHA)):
        if hashlib.sha256(path.read_bytes()).hexdigest() != sha:
            raise AssertionError(f"input drift {path}")
    flat = struct.unpack_from("<11264h", cd.GAMMA.read_bytes(), 72)
    g = np.array(flat, dtype=np.int64).reshape(11, 32, 32)
    c = np.zeros((32, 32), dtype=np.int64)
    for a in range(32):
        c[a, 31-a] = -1 if (a & 21).bit_count() & 1 else 1
    screen = json.loads(cd.SCREEN.read_text())["physical_to_canonical_screen"]
    h = np.array([sum(complex(*phase) * g[int(axis)] for axis, phase in entry.items())
                  for entry in screen], dtype=np.complex128)
    if any(not np.array_equal(h[i] @ h[j] + h[j] @ h[i],
                              2 * (i == j) * np.eye(32))
           for i in range(9) for j in range(9)):
        raise AssertionError("physical H Cl9")
    physical = np.array(struct.unpack_from("<11264b", PHYS.read_bytes(), 16392),
                        dtype=np.int64).reshape(11,32,32)
    hp = physical[2:11]
    p = np.eye(16,dtype=np.int64)
    # Source coefficients are physical vector-spinor components j,beta
    # times a canonical D-radical label alpha. The physical 128 uses the
    # first eight free vector components, with the ninth gamma-trace fixed.
    a = np.array([[9 * (i == j) * p - (hp[j] @ hp[i])[16:, 16:]
                   for j in range(9)] for i in range(9)], dtype=np.int64)
    if any(np.any(sum((hp[j][16:,16:] @ a[i,j] for j in range(9)),
                      np.zeros((16,16), dtype=complex))) for i in range(9)):
        raise AssertionError("physical128 gamma trace")
    covariance = 0
    for r in range(9):
        for s in range(r+1, 9):
            sigma = hp[r] @ hp[s]
            sl, su = sigma[16:,16:], sigma[:16,:16]
            for i in range(9):
                lhs = np.einsum("bd,jda->jba", sl, a[i]) + \
                    np.einsum("jbd,ad->jba", a[i], sl)
                lhs[s] -= 2 * a[i,r]
                lhs[r] += 2 * a[i,s]
                rhs = -2 * a[s] if i == r else 2 * a[r] if i == s else np.zeros_like(lhs)
                if not np.array_equal(lhs, rhs):
                    raise AssertionError(f"Spin9 covariance {(r,s,i)}")
                covariance += lhs.size
    mutant = a.copy()
    mutant[0,0,0,0] += 1
    sigma = hp[0] @ hp[1]
    sl, su = sigma[16:,16:], sigma[:16,:16]
    lhs = np.einsum("bd,jda->jba", sl, mutant[0]) + \
        np.einsum("jbd,ad->jba", mutant[0], sl)
    lhs[1] -= 2 * mutant[0,0]
    lhs[0] += 2 * mutant[0,1]
    if np.array_equal(lhs, -2 * mutant[1]):
        raise AssertionError("coefficient mutation undetected")
    # The saved physical representative is identity on its first eight
    # transverse vector-spinor components. Check the induced ninth slot.
    reps = np.array(struct.unpack_from("<149248i", REPS.read_bytes(), 2120),
                    dtype=np.int64).reshape(583,256)
    for i in range(9):
        for j in range(9):
            for beta in range(16):
                actual = sum(reps[231+(j+2)*32+(beta+16),128+k]
                             * a[i,k//16,k%16] for k in range(128))
                if not np.array_equal(actual, a[i,j,beta]):
                    raise AssertionError("physical128 representative reconstruction")
    raw_s = np.array(struct.unpack_from("<2048i", PHYS.read_bytes(), 8),
                     dtype=np.int64).reshape(32,32,2)
    s_mat = (g[1]-g[6]).astype(complex) @ (raw_s[:,:,0]+1j*raw_s[:,:,1])
    rflat = np.array(struct.unpack_from("<2048q", JOIN.read_bytes(), 8+168),
                     dtype=np.int64).reshape(32,32,2)
    r_mat = rflat[:,:,0]+1j*rflat[:,:,1]
    if not np.array_equal(s_mat @ r_mat,2*np.eye(32)):
        raise AssertionError("physical-canonical spinor inverse")
    if np.count_nonzero(s_mat[:16,:16]) or np.count_nonzero(s_mat[16:,16:]):
        raise AssertionError("spinor join null halves")
    # Physical D labels are dual, but Spin9 matrices in this orthonormal
    # physical basis are skew, so K_phys=-Sigma_phys^T=Sigma_phys.
    # S maps to canonical primal Fock labels. T maps those to canonical
    # dual D labels. A later Fock evaluator must apply T once more.
    scan=s_mat[:16,16:]
    canonical=np.einsum("ijbt,at->ijba",a,scan)
    canonical_checks=0
    for r in range(9):
        for s in range(r+1,9):
            physical_sigma=(hp[r]@hp[s])[16:,16:]
            canonical_sigma=(h[r]@h[s])[:16,:16]
            for i in range(9):
                lhs=np.einsum("bd,jda->jba",physical_sigma,canonical[i])+\
                    np.einsum("jbd,ad->jba",canonical[i],canonical_sigma)
                lhs[s]-=2*canonical[i,r]
                lhs[r]+=2*canonical[i,s]
                rhs=-2*canonical[s] if i==r else 2*canonical[r] if i==s else np.zeros_like(lhs)
                if not np.array_equal(lhs,rhs):
                    raise AssertionError(f"canonical Fock-label covariance {(r,s,i)}")
                canonical_checks+=lhs.size
    t=cd.charge_dual()
    dual=np.zeros_like(canonical)
    for old_label,(new_label,sign) in enumerate(t[:16]):
        dual[:,:,:,new_label]=sign*canonical[:,:,:,old_label]
    dual_checks=0
    for r in range(9):
        for s in range(r+1,9):
            physical_sigma=(hp[r]@hp[s])[16:,16:]
            dual_sigma=-(h[r]@h[s])[:16,:16].T
            for i in range(9):
                lhs=np.einsum("bd,jda->jba",physical_sigma,dual[i])+\
                    np.einsum("jbd,ad->jba",dual[i],dual_sigma)
                lhs[s]-=2*dual[i,r]
                lhs[r]+=2*dual[i,s]
                rhs=-2*dual[s] if i==r else 2*dual[r] if i==s else np.zeros_like(lhs)
                if not np.array_equal(lhs,rhs):
                    raise AssertionError(f"canonical D-dual covariance {(r,s,i)}")
                dual_checks+=lhs.size
    def columns(tensor):
        out=[]
        for i in range(9):
            col=[]
            for j in range(8):
                for beta in range(16):
                    for label in range(16):
                        z=tensor[i,j,beta,label]
                        if z:
                            if complex(int(round(z.real)),int(round(z.imag)))!=z:
                                raise AssertionError("nonintegral source coefficient")
                            col.append((j*16+beta,label,int(round(z.real)),
                                        int(round(z.imag))))
            out.append(col)
        return out
    records=columns(dual)
    fock_records=columns(canonical)
    for dcol,fcol in zip(records,fock_records):
        transported=[]
        for physical,label,re,im in dcol:
            target,sign=t[label]
            transported.append((physical,target,sign*re,sign*im))
        if sorted(transported)!=sorted(fcol):
            raise AssertionError("D-dual to Fock T transport")
    # A nine-vector source is nonzero and independent over characteristic 0.
    matrix = np.zeros((128*16,9), dtype=np.complex128)
    for i,col in enumerate(records):
        for physical,label,re,im in col:
            matrix[physical*16+label,i] += complex(re,im)
    # Integer Gaussian accumulation, not a floating rank estimate.
    sparse = [dict((physical*16+label, complex(re,im))
                   for physical,label,re,im in col) for col in records]
    gram = [[sum(sparse[i].get(k,0).conjugate()*sparse[j].get(k,0)
                 for k in set(sparse[i])|set(sparse[j])) for j in range(9)]
            for i in range(9)]
    if any(gram[i][j] != (2272 if i == j and i < 8 else
                          256 if i == j else 0)
           for i in range(9) for j in range(9)):
        raise AssertionError("exact K9 source Gram/rank")
    payload = {
        "schema":"strict320-K9-N1-source-v1",
        "definition":"A_i(j,beta,alpha)=9 delta_ij delta_beta_alpha - (Gamma_Hj Gamma_Hi)_beta_alpha in physical orthonormal spinors; physical128 free j=0..7; physical D labels transported by T S to canonical D-dual labels",
        "basis":"H physical axes2..10; physical128 coordinates128..255; canonical D-dual radical labels0..15; Fock evaluators apply T once",
        "columns":records,
    }
    fock_payload={"schema":"strict320-K9-N1-source-Fock-v1",
                  "basis":"H physical axes2..10; physical128 coordinates128..255; canonical Fock radical labels0..15",
                  "relation":"Apply T to every D-dual label and its sign in source.json; T squared is identity",
                  "columns":fock_records}
    OUT.mkdir(parents=True, exist_ok=True)
    content=(json.dumps(payload,sort_keys=True,separators=(",",":"))+"\n").encode()
    (OUT/"source.json").write_bytes(content)
    fock_content=(json.dumps(fock_payload,sort_keys=True,separators=(",",":"))+"\n").encode()
    (OUT/"source-fock.json").write_bytes(fock_content)
    receipt={"passed":True,"schema":"strict320-K9-N1-source-receipt-v1",
             "input_sha256":{"gamma":cd.GAMMA_SHA,"screen":cd.SCREEN_SHA,"reps":REPS_SHA,
                             "physical_gamma":PHYS_SHA,"spinor_join":JOIN_SHA},
             "payload_sha256":hashlib.sha256(content).hexdigest(),
             "Fock_payload_sha256":hashlib.sha256(fock_content).hexdigest(),
             "support_per_column":[len(x) for x in records],
             "max_abs_coefficient":max(abs(v) for col in records for rec in col for v in rec[2:]),
             "exact_gram_diagonal":[int(gram[i][i].real) for i in range(9)],
             "covariance_entry_checks":covariance,"gamma_trace_residuals":0,
             "canonical_Fock_label_covariance_entry_checks":canonical_checks,
             "canonical_D_dual_covariance_entry_checks":dual_checks,
             "physical128_reconstruction_checks":9*9*16*16,
             "mutation_detected":True,
             "boundary":"Unique K9,N1 source only. Full external320 coupling, pure01001 high transfer, Fhat lattice, and incoming radical map not yet tested."}
    (OUT/"receipt.json").write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(json.dumps(receipt,sort_keys=True))


if __name__ == "__main__":
    main()
