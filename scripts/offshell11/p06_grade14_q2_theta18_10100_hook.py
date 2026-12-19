#!/usr/bin/env python3
"""Reuse the sealed 10100 D5 transverse120 hook for regular four-form q2."""
from __future__ import annotations

import hashlib
import json
import math
import struct
from pathlib import Path

from p06_grade14_q2_theta18_00010_copies import cyclic
from p06_grade20_q3_20100_longitudinal_export import fifth
from p06_psi_gamma_traceless_highest import WEIGHTS, source_step

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"docs/11d-offshell-work/P06"
OLD=BASE/"actual-image-a3-q1-theta18-hook-transverse-highest.bin"
RECIPE=BASE/"actual-image-a3-q1-hook-transverse-pbw.json"
OUT=BASE/"actual-image-curvature-fourform-grade14-q2-theta18-10100-longitudinal.bin"


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    b=OLD.read_bytes()
    assert b[:8]==b"P06Q1T2!"
    n,den=struct.unpack_from("<Iq",b,8)
    assert len(b)==20+12*n and den==4
    state=dict(struct.unpack_from("<Iq",b,20+12*i) for i in range(n))
    assert state and all(m.bit_count()==18 for m in state)
    assert all(tuple(sum(WEIGHTS[i][a] for i in range(32) if m>>i&1)
                     for a in range(5))==(2,2,2,0,0) for m in state)
    assert all(not source_step(state,r,True) for r in range(4))
    assert not fifth(state)
    gcd=math.gcd(*state.values())
    state={m:v//gcd for m,v in state.items()}
    payload,phases=cyclic(state)
    OUT.write_bytes(b"P06PSGH1"+struct.pack("<I",len(payload))+
                    b"".join(struct.pack("<Iq",m,v) for m,v in sorted(payload.items())))
    recipe=json.loads(RECIPE.read_text())
    assert len(recipe["pbw_expression"])==3 and recipe["target_weight_doubled"]==[2,2,2,0,0]
    receipt={"schema":"p06-grade14-q2-theta18-10100-hook-v1","passed":True,
             "old_a3_source_sha256":sha(OLD),"old_pbw_recipe_sha256":sha(RECIPE),
             "original_denominator":den,"source_numerator_gcd":gcd,
             "source_support":len(state),"five_D5_raising_checks":True,
             "cyclic_phase":phases,"formal_degree":14,
             "payload":str(OUT.relative_to(ROOT)),"payload_sha256":sha(OUT),
             "payload_first":list(min(payload.items())),
             "physical_field_projection":"The regular four-form U i_p source at p=z, A=z wedge B has i_p A=B, identical to the archived H1(V) tensor Lambda3(V) hook transverse120 input. The target Hom scale is free but nonzero by the saved field projector.",
             "scope":"Exact existing 10100 D5 highest theta18 hook source retyped to formal-degree14 CUDA payload. No C_sigma, Fhat, null selector, or other grade14 channels claimed."}
    report=BASE/"actual-image-curvature-fourform-grade14-q2-theta18-10100-hook.json"
    report.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(sha(report),len(payload),gcd)


if __name__=="__main__":main()
