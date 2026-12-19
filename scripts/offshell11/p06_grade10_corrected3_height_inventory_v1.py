#!/usr/bin/env python3
"""Formal fixed-N source-height census on the conditional corrected three-plane."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_full38_post_h4_intersection import rank

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
JOINT=P06/"actual-image-curvature-fourform-grade10-corrected15-h4-joint-quotient-preflight-v1.json"
MANIFEST=P06/"actual-image-curvature-fourform-grade10-full38-source-manifest.json"
HEIGHT=P06/"actual-image-curvature-fourform-grade10-remaining-height-independent-inventory-v2.json"
OUT=P06/"actual-image-curvature-fourform-grade10-corrected3-height-preflight-v1.json"

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    assert not OUT.exists()
    joint,manifest,height=[json.loads(p.read_text()) for p in (JOINT,MANIFEST,HEIGHT)]
    assert all(x["passed"] for x in (joint,manifest,height))
    channels=manifest["ordered_columns"]
    assert len(channels)==38
    rows={}
    for h in range(0,27,2):
        candidates=[]
        for i,x in enumerate(channels):
            q,d,s=x["q"],x["formal_degree"],x["s_power"]
            for n in range(17):
                twice=q-1+n-d//2
                if 0<=d-n<=16 and twice%2==0 and twice//2>=s and n+twice==h:
                    candidates.append(i)
        assert len(candidates)==height["generic_block_count_by_height"][str(h)]
        ranks={}
        for sign in ("plus","minus"):
            b=[[Fraction(v) for v in r] for r in joint["branches"][sign]["conditional_joint_full38_source_basis"]]
            assert len(b)==3
            ranks[sign]=rank([[v[i] for v in b] for i in candidates],3)
        rows[str(h)]={"source_indices":candidates,"generic_block_count":len(candidates),
                      "formal_coordinate_rank":ranks}
    assert all(rows[str(h)]["formal_coordinate_rank"]=={"plus":0,"minus":0} for h in (0,2,4,6))
    assert rows["8"]["formal_coordinate_rank"]=={"plus":3,"minus":3}
    report={"schema":"p06-grade10-corrected3-height-preflight-v1","passed":True,"heights":rows,
            "first_formally_possible_source_height":8,
            "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in (JOINT,MANIFEST,HEIGHT)},
            "scope":"Conditional source-coordinate census only. h0/h2/h4/h6 formal projections vanish, h8 formal projection rank3, both branches. Actual filtered h8 jets and null-selector target/correction remain open; corrected3 source plane itself awaits independent joint-basis audit."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))

if __name__=="__main__":main()
