#!/usr/bin/env python3
"""Full-PBW two-rotor q2 primitive duals on three source-guided h8 rows."""

import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade14_h8_q1_dual_target_probe import allowed_masks, read, write
from p06_grade10_full38_post_h4_intersection import rank

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
SOURCE=P06/"actual-image-curvature-fourform-grade10-h8-q2-formal-sources-v1.json"
DRESSED=P06/"actual-image-curvature-fourform-grade10-corrected3-h8-dressed-input1-allcharge-v1.json"
JOINT=P06/"actual-image-curvature-fourform-grade10-corrected15-h4-joint-quotient-preflight-v1.json"
FORWARD=P06/"actual-image-curvature-fourform-grade12-h7-forward-dual-options.bin"
INVERSE=P06/"actual-image-curvature-fourform-grade12-h7-inverse-dual-options.bin"
EXE=ROOT/"results/p06_grade12_filtered_rotor_d18"
OUT=P06/"actual-image-curvature-fourform-grade10-corrected3-h8-q2-input1-three-dual-v1.json"
OUTPUTS=[3,282,297]
INDICES=[1,2,3,16,17,18,30,35,37]

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def pbw_reverse(output):
    states,starts,sizes,offsets,matrix=fock.load_pbw()
    target={s:i for i,s in enumerate(states)}[output]
    row={}
    for i,state in enumerate(states):
        k=target-starts[i]
        if 0<=k<sizes[i]:
            raw=matrix[offsets[i]+k]
            assert raw%256==0
            factor=raw//256+(660 if i==target else 0)
            if factor:row[state]=factor
    return row

def main():
    assert not OUT.exists()
    source,dressed,joint=[json.loads(p.read_text()) for p in (SOURCE,DRESSED,JOINT)]
    assert all(x["passed"] for x in (source,dressed,joint))
    assert dressed["branches"]["plus"]["dressed_only_rank"]==3
    assert [x["output"] for x in dressed["branches"]["plus"]["dressed_only_witness_rows"]]==OUTPUTS
    entries=[]
    inputs={str(p.relative_to(ROOT)):sha(p) for p in (SOURCE,DRESSED,JOINT,FORWARD,INVERSE,EXE,fock.PBW)}
    for e in source["entries"]:
        path=ROOT/e["payload"]
        assert sha(path)==e["payload_sha256"]
        entries.append((e["name"],read(path,b"P06F14I1")))
        inputs[str(path.relative_to(ROOT))]=sha(path)
    import subprocess
    rows=[]
    right=right_q.right_charge_input(1)
    assert right=={0:-2,32769:1}
    for output in OUTPUTS:
        reverse=pbw_reverse(output)
        functional=defaultdict(int)
        for state,rf in right.items():
            for mid,ff in reverse.items():
                for mask in allowed_masks(state,mid,18):
                    value=fock.source_action(state,fock.terms([(mask,1)])).get(mid,0)
                    if value:functional[mask]+=rf*ff*value
        functional={m:v for m,v in functional.items() if v}
        prefix=f"actual-image-curvature-fourform-grade10-corrected3-h8-q2-dual-1-{output}"
        unit=P06/(prefix+"-unit.bin")
        split=P06/(prefix+"-split.bin")
        split_input=P06/(prefix+"-split-input.bin")
        formal=P06/(prefix+"-formal.bin")
        for p in (unit,split,split_input,formal):assert not p.exists()
        write(unit,b"P06F14I1",functional)
        subprocess.run([str(EXE),str(unit),str(FORWARD),str(split),"8"],check=True,capture_output=True)
        x=read(split,b"P06F14O1")
        write(split_input,b"P06F14I1",x)
        subprocess.run([str(EXE),str(split_input),str(INVERSE),str(formal),"-1"],check=True,capture_output=True)
        y=read(formal,b"P06F14O1")
        vals={}
        for name,src in entries:
            numerator=sum(value*y.get(mask,0) for mask,value in src.items())
            assert numerator%1024==0
            vals[name]=numerator//1024
        for p in (unit,split,split_input,formal):inputs[str(p.relative_to(ROOT))]=sha(p)
        rows.append({"input":1,"output":output,"pbw_reverse":sorted(reverse.items()),
                     "unit_dual_support":len(functional),"split_dual_support":len(x),
                     "formal_dual_support":len(y),"primitive_values":vals})
        print(output, len(functional),len(x),len(y),vals,flush=True)
    dress={x["output"]:x["values"] for x in dressed["dressed_source_output_rows"]}
    matrix=[]
    for row in rows:
        primitive=[row["primitive_values"][e["name"]] for e in source["entries"]]
        matrix.append(primitive+dress[row["output"]])
    branches={}
    for sign in ("plus","minus"):
        basis=[[Fraction(x) for x in v] for v in joint["branches"][sign]["conditional_joint_full38_source_basis"]]
        projected=[[sum(row[k]*v[INDICES[k]] for k in range(9)) for v in basis] for row in matrix]
        branches[sign]={"three_row_rank":rank(projected,3),
                        "selected3_responses":[[str(x) for x in row] for row in projected]}
        print(sign,"full nine-channel rank",branches[sign]["three_row_rank"],flush=True)
    report={"schema":"p06-grade10-corrected3-h8-q2-input1-three-dual-v1","passed":True,
            "source_indices":INDICES,"rows":rows,"full_nine_source_rows":matrix,
            "branches":branches,"input_sha256":inputs,
            "scope":"Three source-guided input1 full-output h8 literal raw target rows on all nine live first-h8 channels, including two-stage primitive q2 dual and dressed all-charge stream. Ambient h7 correction N7+sN5+s²N3+s³N1 and selector remain open."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))

if __name__=="__main__":main()
