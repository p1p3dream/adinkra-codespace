#!/usr/bin/env python3
"""Independent exact phase, vector-variance, and physical128 source audit."""

import hashlib
import json
import struct
from pathlib import Path

import numpy as np

import p06_grade24_h3_type768_highest_gate as highest

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
PHYS = ROOT / "results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin"
JOIN = ROOT / "results/constrained_construction_fock256_join_v1/normal.json.bin"
REPS = ROOT / "results/physical_null_graviton_arrow_v1/device_report.json.bin"
SOURCE = P06 / "actual-image-curvature-fourform-grade24-h3-type768-physical-source.json"
OUT = P06 / "actual-image-curvature-fourform-grade24-h3-type768-adapter-independent-audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def vector_bridge(v):
    label = highest.V[v]
    if not label:
        return {8: -2}
    n = abs(label) - 1
    return {2*n: -1, 2*n+1: -1j if label > 0 else 1j}


def main():
    report = json.loads(SOURCE.read_text())
    assert sha(PHYS) == report["physical_gamma_sha256"]
    assert sha(JOIN) == report["spinor_join_sha256"]
    assert sha(REPS) == report["physical_representatives_sha256"]
    assert sha(P06 / "actual-image-curvature-fourform-grade24-h3-type768-highest.json") == report["highest_sha256"]
    gamma = np.asarray(highest.read_gamma(), dtype=np.int64)
    raw_s = np.frombuffer(PHYS.read_bytes(), dtype="<i4", count=2048, offset=8).reshape(32,32,2)
    transform = (gamma[1]-gamma[6]) @ (raw_s[:,:,0]+1j*raw_s[:,:,1])
    raw_inverse = np.frombuffer(JOIN.read_bytes(), dtype="<i8", count=2048, offset=176).reshape(32,32,2)
    inverse = raw_inverse[:,:,0]+1j*raw_inverse[:,:,1]
    assert np.array_equal(transform @ inverse, 2*np.eye(32))
    physical_gamma = np.frombuffer(PHYS.read_bytes(), dtype="i1", count=11264, offset=16392).reshape(11,32,32)
    vector_checks = 0
    for v, index in enumerate(highest.PHYSICAL_GAMMA_INDEX):
        lhs = inverse @ gamma[index] @ transform
        rhs = sum(value*physical_gamma[2+j] for j,value in vector_bridge(v).items())
        assert np.array_equal(lhs,rhs)
        vector_checks += 1024
    phases = tuple(json.loads((P06 / "actual-image-curvature-fourform-grade24-h3-type768-highest.json").read_text())["abstract_spinor_phase_from_physical"])
    roots = [(gamma[2+i] @ gamma[8+i]) for i in range(3)] + [gamma[5] @ gamma[0]]
    root_checks = 0
    for root, operator in enumerate(roots):
        assert np.count_nonzero(operator[16:,:16]) == 0
        for a in range(16):
            target = highest.spin_raise(a,root)
            expected = np.zeros(16,dtype=np.int64)
            if target is not None:
                expected[target] = phases[target]*phases[a]
            assert np.array_equal(operator[:16,a],expected)
            root_checks += 16
    reps = np.frombuffer(REPS.read_bytes(),dtype="<i4",count=149248,offset=2120).reshape(583,256)
    hp = physical_gamma[2:11,16:,16:]
    source_checks = 0
    reconstructed_support=[]
    for source in report["sources"]:
        pairs = {(b,c) for _,b,c,_,_ in source["records"]}
        full={}
        for b,c in pairs:
            free=np.zeros(128,dtype=np.complex128)
            for n,bb,cc,real,imag in source["records"]:
                if (bb,cc)==(b,c):
                    assert n<128
                    free[n]=real+1j*imag
            for j in range(9):
                for beta in range(16):
                    value=sum(reps[231+(j+2)*32+beta+16,128+k]*free[k] for k in range(128))
                    if j<8: assert value==free[16*j+beta]
                    if value: full[(j,beta,b,c)]=value
                    source_checks += 1
            for alpha in range(16):
                assert sum(hp[j,alpha,beta]*full.get((j,beta,b,c),0) for j in range(9) for beta in range(16))==0
                source_checks += 1
        assert len(full)==source["full_vector_spinor_support"]
        reconstructed_support.append(len(full))
    result={
        "schema":"p06-grade24-h3-type768-adapter-independent-audit-v1",
        "vector_gamma_conjugation_entries":vector_checks,
        "physical_spinor_root_phase_entries":root_checks,
        "physical128_reconstruction_and_gamma_trace_checks":source_checks,
        "free_source_support":[len(x["records"]) for x in report["sources"]],
        "full_reconstructed_support":reconstructed_support,
        "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in [SOURCE,PHYS,JOIN,REPS,P06 / "actual-image-curvature-fourform-grade24-h3-type768-highest.json"]},
        "scope":"Typed Spin9 source Clebsch only. No F(1), C_sigma, intrinsic selector, or correction-space rank claim."
    }
    OUT.write_text(json.dumps(result,sort_keys=True,indent=2)+"\n")
    print(OUT,sha(OUT))


if __name__=="__main__":
    main()
