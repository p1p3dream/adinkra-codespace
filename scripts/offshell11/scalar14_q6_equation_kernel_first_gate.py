#!/usr/bin/env python3
"""Exact first gate for a q²-only equation-kernel alternative."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
Q=ROOT/"results/constrained_construction_scalar14_qn_v1/normal.json"
Q_SHA="edf1c8037ddedd85a6e98a59544d5200b63d5a8dea9f572f4dce98416a06c6da"
IMAGE=ROOT/"results/constrained_construction_scalar14_image_generator_v1/normal.json"
IMAGE_SHA="023d7fe36314d8dbb2c588bd3f9916acf4c39f3e6460a7ea5022e4bbf8b31ef8"
OUT=ROOT/"results/direct_splitting_scalar14_q6_equation_kernel_20261031/receipt.json"
N=14


def square(a):
    return [[sum(a[i][k]*a[k][j] for k in range(N)) for j in range(N)]
            for i in range(N)]


def apply(a,v,m,d):
    return [sum(a[i][j]*v[j] for j in range(N))-m*m*d*v[i]
            for i in range(N)]


def projection(a,v,d):
    for m in range(9):
        if m!=6:v=apply(a,v,m,d)
    return v


def main():
    for path,sha in ((Q,Q_SHA),(IMAGE,IMAGE_SHA)):
        if hashlib.sha256(path.read_bytes()).hexdigest()!=sha:
            raise AssertionError(f"input drift {path}")
    q=json.loads(Q.read_text());image=json.loads(IMAGE.read_text())
    if not q["passed"] or not image["passed"] or image["valuation"]!=3:
        raise AssertionError("scalar14 input contract")
    qnum=[q["q_numerator"][N*i:N*i+N] for i in range(N)]
    nnum=[q["N_numerator"][N*i:N*i+N] for i in range(N)]
    for item in image["degree_projections"]:
        k=item["degree"];u=item["u_num"]
        if any(sum(nnum[i][j]*u[j] for j in range(N))!=
               q["N_denominator"]*k*u[i] for i in range(N)):
            raise AssertionError("N-degree basis mismatch")
    # The saved exact Fhat image generator is sum_k s^(3+(13-k)/2)u_k.
    # At s=1 its numerator over denominator 64 is this sum.
    m1=[sum(64*item["u_num"][i]//item["u_den"]
            for item in image["degree_projections"]) for i in range(N)]
    d=q["q_denominator"]**2
    a=square(qnum)
    if any(apply(a,m1,6,d)):
        raise AssertionError("scalar image is not q-squared-36 eigenvector")
    p6=projection(a,m1,d)
    support=[i for i,x in enumerate(p6) if x]
    if support!=[12,13] or any(apply(a,p6,6,d)):
        raise AssertionError("q6 scalar overlap/eigencheck")
    # A one-entry q mutation must break the exact eigenvector identity.
    mutant=[row[:] for row in qnum]
    first=(1,12)
    if not mutant[first[0]][first[1]]:
        raise AssertionError("q mutation coordinate drift")
    mutant[first[0]][first[1]]+=1
    ma=square(mutant)
    mp=projection(ma,m1,d)
    if not any(apply(ma,mp,6,d)):
        raise AssertionError("q mutation undetected")
    report={"schema":"scalar14-q6-equation-kernel-first-gate-v1","passed":True,
            "input_sha256":{"qN":Q_SHA,"scalar_image":IMAGE_SHA},
            "scalar_image_at_s1_numerator_denominator":64,
            "q_denominator":q["q_denominator"],
            "unnormalized_P6_definition":"product_(m=0..8,m!=6)(Qnum^2-m^2*qden^2 I)",
            "P6_scalar_image_support":support,
            "P6_scalar_image_coordinates":{str(i):str(p6[i]) for i in support},
            "scalar_image_q_squared_eigenvalue":36,
            "q6_eigen_residual":0,"q_entry_mutation_detected":True,
            "consequence":"At s=1 the scalar image is itself a nonzero q^2=36 eigenvector, as are the two incoming high16 lines. Any polynomial f(q^2,1) that annihilates this scalar also vanishes at 36 and cannot detect those incoming lines at the same momentum. This excludes the q^2-only equation-kernel shortcut at this slice, not arbitrary local equation maps.",
            "boundary":"Exact scalar14 unit-momentum spectral screen. No global polynomial equation kernel, off-shell action, or irreducibility claim."}
    OUT.parent.mkdir(parents=True,exist_ok=True)
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"passed":True,"support":support,
                      "receipt":str(OUT.relative_to(ROOT))}))


if __name__=="__main__":main()
