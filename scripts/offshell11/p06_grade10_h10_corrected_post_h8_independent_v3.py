#!/usr/bin/env python3
"""Independent full live-source and exact rank audit of corrected h10 rows."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
D=ROOT/"docs/11d-offshell-work/P06"


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def get(name,digest):
    p=D/name;assert sha(p)==digest,(name,sha(p))
    j=json.loads(p.read_text());assert j["passed"]
    return j


def rank(rows):
    if not rows:return 0
    a=[[Fraction(x) for x in row] for row in rows]
    p=0
    for c in range(len(a[0])):
        k=next((i for i in range(p,len(a)) if a[i][c]),None)
        if k is None:continue
        a[k],a[p]=a[p],a[k]
        z=a[p][c];a[p]=[x/z for x in a[p]]
        for i in range(len(a)):
            if i!=p and a[i][c]:
                z=a[i][c];a[i]=[x-z*y for x,y in zip(a[i],a[p])]
        p+=1
        if p==len(a):break
    return p


producer=get("actual-image-curvature-fourform-grade10-h10-corrected-post-h8-two-row-binder-v3.json","a264c291457aa0bb3a4e9319e4e8a9b2d74a111c54a5ab3619b00574d6cc9029")
parent=get("actual-image-curvature-fourform-grade10-h6-h8-corrected-joint-six-row-independent-v1.json","51f2554eb69ca80f0fb67dc91f3ff3aca65e773847ac232f4c5c827408cd668d")
parent_basis=get("actual-image-curvature-fourform-grade10-h6-h8-corrected-joint-six-row-binder-v1.json","69cc2d68decc2565b71c514408e644fbfc1e2db5fd289d358be04ce5b29165c2")
old=get("actual-image-curvature-fourform-grade10-h10-full-active-two-row-binder-v1.json","148991afc5243da5438d1be03ccd0c60466a9ef2e2253e93d15a49d374a65c45")
q1=get("actual-image-curvature-fourform-grade10-h10-q1-pair-dual-v1.json","3f1676d5b0a7272530d29d8bb316315c07c56d9f3913a220090e3632a1684841")
q1check=get("actual-image-curvature-fourform-grade10-h10-q1-two-stage-crosscheck-v1.json","0ea01947649dbb7bacab95efe9f3fd30aaf272945547a132b9e9e96ac9af9c12")
q3=get("actual-image-curvature-fourform-grade10-h10-q3-four-source-dual-v1.json","af6bfc42e67e1ab5d359072aacc9d8e20e50b07303454dbfc6438216d3ba38f0")
q3check=get("actual-image-curvature-fourform-grade10-h10-q3-pair-crosscheck-v1.json","b6ad875c1d118886fc90501383ed9e9394b0b4773e34aafb57f30f496dd81aea")
i22=get("actual-image-curvature-fourform-grade10-h10-index22-two-rotor-independent-v1.json","2afbad3edf3f762b8d45519aa2f6c3c477845d54d59d734998db45be8e3c1b8f")
i32=get("actual-image-curvature-fourform-grade10-h10-index32-original-forward-independent-v2.json","078de57aef7ff422e67cb297fcafa3d96a1a6da829fe4e7ce1387c25b7aff142")
inherited=get("actual-image-curvature-fourform-grade10-h10-inherited-two-row-preflight-v1.json","9290f99f727635a64125a88784a0f48638f191dcee298f4fb70228f00c507154")
ambient=get("actual-image-curvature-fourform-grade14-h10-two-row-necessary-independent-audit.json","0b877cbfbda09af76e811beb3c034fb6ad3fdf7cc418f149ed65bc05f5dea019")
manifest=get("actual-image-curvature-fourform-grade10-full38-source-manifest.json","1c4f616d2a8adcfb00a8ddc73112375a59e91674ab303813498c60b3a83e07b2")
for p,h in producer["input_sha256"].items():assert sha(ROOT/p)==h,p
assert producer["supersedes_old_zero_filled_v1_sha256"]=="70338a3b90016e7f2e6477d3855b1b6419d35fef17e58971e56a606c08bbb777"
assert producer["selected_rows"]==[[2452,1641],[27031,5739]]
assert ambient["passed"] and producer["ambient_h9_correction"]
assert len(q1check["rows"])==2 and len(q3check["entries"])==8

candidate=[]
for i,e in enumerate(manifest["ordered_columns"]):
    q,d,s=e["q"],e["formal_degree"],e["s_power"]
    z=11-q+d//2
    if z%2:continue
    N=z//2
    if not 0<=N<=d:continue
    order_num=q-1+N-d//2
    if order_num%2:continue
    order=order_num//2
    if order>=s:candidate.append(i)
assert candidate==producer["all_generic_h10_candidate_indices"]
rows=producer["full38_target_rows"]
assert len(rows)==2 and all(len(x)==38 for x in rows)
for r in range(2):
    old_row=old["selected_rows"][r]["full38_target_row"]
    assert rows[r][0]==int(q1["rows"][r]["source_value"])
    assert rows[r][0]==q1check["rows"][r]["source_value"]
    assert rows[r][4:8]==list(q3["rows"][r]["source_values"].values())
    assert rows[r][4:8]==[x["source_value"] for x in q3check["entries"] if x["input"]==producer["selected_rows"][r][0]]
    assert [rows[r][i] for i in inherited["inherited_g10_source_indices"]]==[
        int(x) for x in inherited["two_by_five_inherited_raw_target_matrix"][r]]
    assert rows[r][22]==i22["rows"][r]["direct_clifford_value"]
    assert rows[r][32]==i32["rows"][r]["value"]
    if r==0:
        assert [i for i in range(38) if rows[r][i]!=old_row[i]]==[22,32]
    else:
        assert rows[r]==old_row

checks={}
for sign in ("plus","minus"):
    basis=[[Fraction(x) for x in v] for v in parent_basis["branches"][sign]["corrected_full38_source_basis"]]
    assert len(basis)==rank(basis)==16
    live=[i for i in candidate if any(v[i] for v in basis)]
    assert live==producer["live_indices_on_corrected16"]
    projected=[[sum(Fraction(x)*b for x,b in zip(row,v)) for v in basis] for row in rows]
    assert rank(projected)==2
    saved=[[Fraction(x) for x in v] for v in producer["branches"][sign]["corrected_full38_source_basis"]]
    assert len(saved)==rank(saved)==14
    assert rank(basis+saved)==16
    assert all(sum(Fraction(x)*b for x,b in zip(row,v))==0 for row in rows for v in saved)
    old_projected=[[sum(Fraction(x)*b for x,b in zip(old["selected_rows"][r]["full38_target_row"],v)) for v in basis] for r in range(2)]
    correction=[projected[r][10]-old_projected[r][10] for r in range(2)]
    assert correction==[Fraction(43084800000),Fraction(0)]
    checks[sign]={"live_h10_indices":live,"two_row_rank":2,"necessary_remaining_dimension":14,
                  "stale_row_vector10_adjustment":[str(x) for x in correction]}

result={
    "schema":"p06-grade10-h10-corrected-post-h8-independent-v2",
    "passed":True,
    "scope":"Independent complete candidate-height inventory, live-coordinate audit on corrected16, source-path bindings for q1 pair contractor, q3 two-stage dual, omitted idx22/32 higher jets and inherited dressed grade14 rows, exact two-row rank2 and saved14D kernel both signs. Same literal h9 ambient correction zeros are inherited. No later selector or full grade10 exclusion.",
    "selected_rows":producer["selected_rows"],"candidate_indices":candidate,
    "branch_checks":checks,"producer_sha256":sha(D/"actual-image-curvature-fourform-grade10-h10-corrected-post-h8-two-row-binder-v3.json"),
    "idx22_independent_sha256":sha(D/"actual-image-curvature-fourform-grade10-h10-index22-two-rotor-independent-v1.json"),
    "idx32_independent_v2_sha256":sha(D/"actual-image-curvature-fourform-grade10-h10-index32-original-forward-independent-v2.json"),
    "joint_h6_h8_independent_sha256":sha(D/"actual-image-curvature-fourform-grade10-h6-h8-corrected-joint-six-row-independent-v1.json"),
}
out=D/"actual-image-curvature-fourform-grade10-h10-corrected-post-h8-independent-v3.json"
out.write_text(json.dumps(result,sort_keys=True,separators=(",",":"))+"\n")
print(out,sha(out))
