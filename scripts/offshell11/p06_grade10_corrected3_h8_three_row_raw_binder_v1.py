#!/usr/bin/env python3
"""Exact full-nine-source h8 raw three-row determinant on corrected three-plane."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_full38_post_h4_intersection import rank

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
NAMES=[
 "actual-image-curvature-fourform-grade10-corrected3-h8-q2-input0-three-dual-v1.json",
 "actual-image-curvature-fourform-grade10-corrected3-h8-q2-primal-independent-v1.json",
 "actual-image-curvature-fourform-grade10-corrected3-h8-q2-input1-three-dual-v1.json",
 "actual-image-curvature-fourform-grade10-corrected3-h8-input1-primal-independent-v1.json",
 "actual-image-curvature-fourform-grade10-corrected15-h4-joint-quotient-preflight-v1.json",
 "actual-image-curvature-fourform-grade10-corrected15-h4-joint-independent-v1.json",
]
OUT=P06/"actual-image-curvature-fourform-grade10-corrected3-h8-three-row-raw-binder-v1.json"

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def det3(a):
    return a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])-a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])+a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0])

def main():
    assert not OUT.exists()
    paths=[P06/n for n in NAMES]
    zero,zero_ind,one,one_ind,joint,joint_ind=[json.loads(p.read_text()) for p in paths]
    assert all(x["passed"] for x in (zero,zero_ind,one,one_ind,joint,joint_ind))
    assert zero_ind["input_sha256"][str(paths[0].relative_to(ROOT))]==sha(paths[0])
    assert one_ind["input_sha256"][str(paths[2].relative_to(ROOT))]==sha(paths[2])
    assert joint_ind["input_sha256"][str(paths[4].relative_to(ROOT))]==sha(paths[4])
    assert zero["source_indices"]==one["source_indices"]==[1,2,3,16,17,18,30,35,37]
    rows=[(0,296,zero["full_nine_source_rows"][1]),
          (1,3,one["full_nine_source_rows"][0]),
          (1,282,one["full_nine_source_rows"][1])]
    branches={}
    for sign in ("plus","minus"):
        b=[[Fraction(x) for x in v] for v in joint["branches"][sign]["conditional_joint_full38_source_basis"]]
        matrix=[[sum(raw[k]*v[i] for k,i in enumerate(zero["source_indices"])) for v in b]
                for _,_,raw in rows]
        determinant=det3(matrix)
        assert determinant and rank(matrix,3)==3
        branches[sign]={"three_by_three_selected_matrix":[[str(x) for x in r] for r in matrix],
                        "determinant":str(determinant),"raw_target_rank":3}
        print(sign,"raw rank3",flush=True)
    result={"schema":"p06-grade10-corrected3-h8-three-row-raw-binder-v1","passed":True,
            "literal_rows":[[a,b] for a,b,_ in rows],
            "full_nine_source_target_rows":[raw for _,_,raw in rows],
            "h8_source_indices":zero["source_indices"],"branches":branches,
            "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in paths},
            "scope":"Full-nine-source all-output-charge raw h8 rank3 on corrected necessary3. Complete preceding h7 N1/N3/N5/N7 ambient corrections, selector, and grade-ten family verdict remain open."}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))

if __name__=="__main__":main()
