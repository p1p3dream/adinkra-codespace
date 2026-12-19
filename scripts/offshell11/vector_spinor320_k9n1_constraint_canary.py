#!/usr/bin/env python3
"""Bounded M/N spectral canary for two strict 320 K9,N1 source columns."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import vector_grade14_strict_source_b8_probe as b8
import vector_grade14_strict_source_q_screen as q
import vector_spinor320_pure_k9n1_high_probe as high

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/"results/direct_splitting_vector_spinor320_k9n1_constraint_canary_20261031/receipt.json"
SOURCE_SHA="341870f12fe38e4a8a14a9265ca0c1f49a7b3d4bb263eb8393ad86716ca43ee6"


def main():
    if hashlib.sha256(high.SOURCE.read_bytes()).hexdigest()!=SOURCE_SHA:
        raise AssertionError("K9 Fock source drift")
    _,inverse=high.cd.read_join()
    source=high.k9_sources(inverse,7)
    terms=b8.b8_terms()
    t=high.cd.charge_dual()
    complement=1536*pow(13,-1,q.P)%q.P
    rows=[]
    for i in (0,8):
        v={(f<<8)|r:q.scalar(z) for (f,r),z in source[i].items()}
        v={k:x for k,x in v.items() if x}
        p3,p8=q.q_project(v,3),q.q_project(v,8)
        observed=b8.b8_apply(p3,terms,t)
        residual=b8.linear(observed,1,p3,-complement)
        if p8 or residual or not p3:
            raise AssertionError(f"K9 source spectral canary {i}")
        rows.append({"K9_column":i,"source_support":len(v),"q3_support":len(p3),
                     "q8_support":len(p8),"scaled_B8_minus_960_support":len(residual)})
    mixed=q.q_project({59294:1},3)
    if not mixed or not b8.linear(b8.b8_apply(mixed,terms,t),1,mixed,-complement):
        raise AssertionError("672-branch negative control undetected")
    report={"schema":"strict320-K9N1-constraint-canary-v1","passed":True,
            "modulus":q.P,"source_Fock_sha256":SOURCE_SHA,
            "B8_Weyl_terms":len(terms),"rows":rows,
            "mixed_672_control_detected":True,
            "boundary":"Two source columns and one auxiliary Fock column at one prime. This is a canary only; exact all-O C_sigma membership follows from the separately proved full Spin9 type9 annihilation theorem and the K9 covariance receipt."}
    OUT.parent.mkdir(parents=True,exist_ok=True)
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(json.dumps(report,sort_keys=True))


if __name__=="__main__":main()
