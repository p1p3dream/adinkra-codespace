#!/usr/bin/env python3
"""Independent q5 h0 right-Q, source, left-F row and height audit."""

from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

import numpy as np

import p06_grade14_q5_h0_independent_audit as source
import p06_grade20_common_parameter_independent_audit as rotor
import p06_grade20_q1_h3_selector_independent_audit as action
import p06_grade24_h3_f1_probe as pbw

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"docs/11d-offshell-work/P06"
PRIMARY=BASE/"actual-image-curvature-fourform-grade14-q5-h0-selector-gate.json"
FULL=BASE/"actual-image-curvature-fourform-grade14-full20-rank.json"
JETS=BASE/"actual-image-curvature-fourform-grade14-first-hook-common-jets.json"
OUT=BASE/"actual-image-curvature-fourform-grade14-q5-h0-selector-independent-audit.json"


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    p=json.loads(PRIMARY.read_text())
    full=json.loads(FULL.read_text())
    jets=json.loads(JETS.read_text())
    q5=next(e for e in jets["entries"] if e["name"]=="q5-theta24-30010")
    h0=next(b for b in q5["blocks"] if b["height"]==0)
    assert h0["N"]==h0["s_order"]==0 and h0["terms"]==70
    split=source.parse(source.H0,b"P06H14J1")
    raw=source.GAMMA.read_bytes()
    g=np.array(struct.unpack_from("<11264h",raw,72),dtype=np.int64).reshape(11,32,32)
    forward=np.eye(32,dtype=np.int64)+g[0]@(g[1]+g[6])
    unit=rotor.exterior(split,forward,16)
    assert len(unit)==17920
    archive=pbw.load_pbw()
    after,out=action.run(sorted(unit.items()),32389,archive)
    expected={28566:3168000,40809:-3168000,26886:12672000,38409:-12672000}
    assert out==expected and len(after)==80
    mutant=1591738368
    assert split[mutant]==300
    delta_unit=rotor.exterior({mutant:1},forward,16)
    _,delta_out=action.run(sorted(delta_unit.items()),32389,archive)
    assert delta_out.get(28566,0)==10560
    # A regular source at momentum degree q, formal degree d=18-2q,
    # and split radical degree N has boost exponent
    # ord_s=(q-1+N-d/2)/2. This must be nonnegative. Hence N>=2(5-q)
    # for q<=5, giving height h=N+2ord_s>=2(5-q).
    # For q>5 the N=0 bound yields h>=2(q-5).
    lower={q:(2*abs(q-5)) for q in range(1,9)}
    assert {str(k):v for k,v in lower.items()}==p["source_height_lower_bounds_by_q"]
    names=full["ordered_columns"]
    assert len(names)==20 and names[-1]==q5["name"]
    for name in names[:-1]:
        q=int(name[1]); bound=lower[q]
        if q==5:
            assert name in ("q5-theta24-00100","q5-theta24-20100-s1")
            bound+=2
        assert bound>=2
    coefficients={}
    for branch in ("plus","minus"):
        k=full["branches"][branch]["C_integer_kernel_basis"]
        assert len(k)==17
        coefficients[branch]=[v[-1] for v in k]
        assert sum(x!=0 for x in coefficients[branch])==1
        assert coefficients[branch][-1]==360
    assert p["row"]["value"]==out[28566]
    assert p["split_source_mutation"]["delta_if_plus_one"]==delta_out[28566]
    report={"schema":"p06-grade14-q5-h0-selector-independent-audit-v1",
            "passed":True,
            "bindings":{str(x.relative_to(ROOT)):sha(x) for x in
                        (PRIMARY,FULL,JETS,source.H0,source.OUT,pbw.PBW,pbw.GAMMA)},
            "split_source_terms":len(split),"unit_source_terms":len(unit),
            "F_T_right_r_input":32389,"after_T_support":len(after),
            "F_T_right_r_output":sorted(out.items()),
            "source_mutation_delta_at_28566":delta_out[28566],
            "other_19_source_height_lower_bound":2,
            "q5_coefficient_on_C_kernel_basis":coefficients,
            "scope":"Necessary grade14 first-selector gate on common regular A'=w1 wedge B: the unique q5 theta24 30010 h0 coefficient must vanish, reducing the nonnull constrained source space from 17 to 16 dimensions. No statement about remaining sources, cross grades, image-only descent or full off-shell complex."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"receipt":str(OUT.relative_to(ROOT)),"sha256":sha(OUT),
                      "value":out[28566],"mutation":delta_out[28566]}))


if __name__=="__main__":main()
