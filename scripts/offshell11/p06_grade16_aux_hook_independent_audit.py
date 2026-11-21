#!/usr/bin/env python3
"""Independent inverse-cyclic and PBW checks for grade-16 q4/q5 hook payloads."""

from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

from p06_curvature_fourform_theta28_scalar_gate import sign
from p06_grade20_q3_20100_longitudinal_export import fifth
from p06_psi_gamma_traceless_highest import WEIGHTS, source_step


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def reverse(x: int) -> int:
    return int(f"{x:032b}"[::-1],2)


def parse(path: Path, magic: bytes) -> dict[int,int]:
    b=path.read_bytes()
    assert b[:8]==magic
    n=struct.unpack_from("<I",b,8)[0]
    assert len(b)==12+12*n
    out=dict(struct.unpack_from("<Iq",b,12+12*i) for i in range(n))
    assert len(out)==n
    return out


def reconstruct(gpu: dict[int,int], degree: int, phase: int) -> dict[int,int]:
    original={}
    for input_mask,value in gpu.items():
        assert input_mask.bit_count()==32-degree
        mask=reverse(input_mask^0xFFFFFFFF)
        factor=-1 if (degree*(degree-1)//2)&1 else 1
        for i in range(32):
            if mask>>i&1:factor*=sign(i)
        original[mask]=value*phase*factor
    return original


def main() -> None:
    src=P06/"actual-image-curvature-fourform-grade16-aux-hook-sources.json"
    cyc=P06/"actual-image-curvature-fourform-grade16-aux-hook-cyclic.json"
    s,c=json.loads(src.read_text()),json.loads(cyc.read_text())
    assert s["passed"] and c["passed"]
    assert c["input_sha256"][str(src.relative_to(ROOT))]==sha(src)
    counts=[]
    for payload in c["payloads"]:
        label,copy,degree=payload["label"],payload["copy"],payload["theta_degree"]
        item=next(x for x in s["q4_20010" if label=="20010" else "q5_20100"] if x["copy"]==copy)
        gpu=parse(ROOT/payload["payload"],b"P06PSGH1")
        desc=parse(ROOT/item["descendant_payload"],b"P06G16L1")
        assert sha(ROOT/payload["payload"])==payload["payload_sha256"]
        assert sha(ROOT/item["descendant_payload"])==item["descendant_sha256"]
        assert payload["cyclic_phase_products"]==[-1]
        assert reconstruct(gpu,degree,-1)==desc
        assert all(not source_step(desc,r,True) for r in range(4))
        assert not fifth(desc)
        assert all(m.bit_count()==degree and tuple(sum(WEIGHTS[i][a] for i in range(32) if m>>i&1)
                                                   for a in range(5))==(2,2,2,0,0) for m in desc)
        counts.append((label,copy,len(desc)))
    assert counts==[("20010",1,8252),("20010",2,10088),("20100",1,1118)]
    q4a=parse(ROOT/s["q4_20010"][0]["descendant_payload"],b"P06G16L1")
    q4b=parse(ROOT/s["q4_20010"][1]["descendant_payload"],b"P06G16L1")
    assert set(q4a)!=set(q4b)
    field=json.loads((P06/"actual-image-curvature-fourform-grade16-q5-20100-field-pairing.json").read_text())
    assert field["passed"] and field["physical_opposite_invariant_pairing"]=="180"
    receipt={"schema":"p06-grade16-aux-hook-independent-audit-v1","passed":True,
             "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in (src,cyc,P06/"actual-image-curvature-fourform-grade16-q5-20100-field-pairing.json")},
             "payloads":[{"label":a,"copy":b,"terms":n} for a,b,n in counts],
             "q4_two_copy_independence_by_distinct_support":True,
             "q5_field_pairing_nonzero_in_harmonic_sym4_convention":"180",
             "scope":"Independent all-mask inverse cyclic transport, D5 highest/weight and q4 two-copy independence for the three grade16 q4/q5 hooks. Exact q5 field-side nonzero is bound to separate harmonic H4 pairing; no GPU C_sigma/Fhat or selector inference."}
    out=P06/"actual-image-curvature-fourform-grade16-aux-hook-independent-audit.json"
    out.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(out,sha(out))


if __name__=="__main__":main()
