#!/usr/bin/env python3
"""Exact common-parameter h3 hook target rows, without selector inference."""
from __future__ import annotations

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as base
import p06_grade24_h3_right_q_type768_probe as gate
from p06_selector_exterior_block_rotor import transform

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
Q3 = P06 / "actual-image-curvature-fourform-grade16-q1-q3-common-parameter-jets.json"
Q5 = P06 / "actual-image-curvature-fourform-grade16-aux-hook-common-jets.json"
JOIN = P06 / "actual-image-curvature-fourform-grade16-full13-stream-rank.json"
OUT = P06 / "actual-image-curvature-fourform-grade16-h3-hook-target-preflight.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path: Path) -> dict[int, int]:
    blob = path.read_bytes()
    assert blob[:8] == b"P06H16J1"
    n = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12*n
    result = dict(struct.unpack_from("<Iq", blob, 12 + 12*i) for i in range(n))
    assert len(result) == n
    return result


def action(prepared, records, pbw, inverse, state):
    radical = gate.right_charge_input(state)
    checks = base.verify_paired_antisymmetry(records, prepared, radical.keys())
    after = defaultdict(int)
    for start, factor in radical.items():
        for target, value in base.source_action(start, prepared).items():
            after[target] += factor*value
    after = {k:v for k,v in after.items() if v}
    output, _ = gate.left_f_after_t(after, pbw, inverse)
    return after, output, checks


def main() -> None:
    q3 = json.loads(Q3.read_text())
    q5 = json.loads(Q5.read_text())
    join = json.loads(JOIN.read_text())
    assert q3["passed"] and q5["passed"] and join["passed"]
    gb = base.GAMMA.read_bytes()
    assert gb[:8] == b"SQPGATE1"
    gamma = np.frombuffer(gb, dtype="<i2", count=11*32*32, offset=72).astype(np.int64).reshape(11,32,32)
    forward = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1]+gamma[6])
    pbw = base.load_pbw()
    inverse = {state: index for index,state in enumerate(pbw[0])}
    assert len(inverse) == 65536
    entries = []
    for label, copy, receipt, scale in (("q3",1,q3,32),("q3",3,q3,32),("q5",1,q5,8)):
        if label == "q3":
            row = next(x for x in receipt["rows"] if x["label"] == f"q3-20100-copy{copy}")
            block = next(x for x in row["blocks"] if x["height"] == 3)
            path = ROOT / block["payload"]
            digest = block["payload_sha256"]
        else:
            row = next(x for x in receipt["entries"] if x["label"] == "20100" and x["copy"] == copy)
            block = next(x for x in row["blocks"] if x["height"] == 3)
            path = ROOT / block["split_payload"]
            digest = block["split_payload_sha256"]
        assert sha(path) == digest
        split = read(path)
        assert all((mask & 65535).bit_count() in (1,3) for mask in split)
        unit = transform(split, forward)
        # Common rotor coefficient is 2^(-d/2); all exact blocks retain
        # the same positive integer scale used in their archived receipts.
        assert scale in (8,32)
        records = sorted(unit.items())
        prepared = base.terms(records)
        rows = {}
        for input_state in (54817,5864,6169,27031):
            after, output, checks = action(prepared, records, pbw, inverse, input_state)
            rows[str(input_state)] = {
                "after_T_support": len(after), "F_T_right_r": [[k,v] for k,v in sorted(output.items())],
                "direct_term_checks": checks,
            }
        degree = 10 if label == "q3" else 6
        entries.append({"label":label,"copy":copy,"split_payload":str(path.relative_to(ROOT)),
                        "split_sha256":digest,"split_terms":len(split),"unit_terms":len(unit),
                        "unit_source_integer_scale":2**degree,
                        "factor_to_common_integer_scale_1024":1024//(2**degree),
                        "rows":rows})
    receipt = {"schema":"p06-grade16-h3-hook-target-preflight-v1","passed":True,
               "valid_selector_inference":False,
               "scope":"Raw common-A' Fhat*T*right-r target rows for q3 and q5 hook channels only. No full-kernel or correction quotient conclusion.",
               "normalization":"All split payloads are actual T(A') with i_p A'=B/2. Forward rotor gives 2^d times true unit source: q3 d10 scale1024, q5 d6 scale64. Multiply q5 target rows by16 before combining with the C-kernel at common integer scale1024. Each field Hom scalar remains free.",
               "entries":entries,
               "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in (Q3,Q5,JOIN,base.GAMMA,base.PBW)}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))
    for entry in entries:
        print(entry["label"],entry["copy"],[(x,len(v["F_T_right_r"])) for x,v in entry["rows"].items()])


if __name__ == "__main__":
    main()
