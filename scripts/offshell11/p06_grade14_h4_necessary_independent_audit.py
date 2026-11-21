#!/usr/bin/env python3
"""Independent exact rank and dependency audit of grade14 h4 reduction."""
import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
PRIMARY=P06/"actual-image-curvature-fourform-grade14-h4-necessary-reduction.json"
PREV=P06/"actual-image-curvature-fourform-grade14-h0-h2-necessary-reduction.json"
FULL=P06/"actual-image-curvature-fourform-grade14-full20-rank.json"
TARGET=P06/"actual-image-curvature-fourform-grade14-h4-three-source-target-rank.json"
AUDITS=[P06/"actual-image-selector-grade14-h4-n3-first-raw-independent-audit.json",
        P06/"actual-image-selector-grade14-h4-n3-second-raw-independent-audit.json"]
OUT=P06/"actual-image-curvature-fourform-grade14-h4-necessary-independent-audit.json"


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(rows):
    a=[[Fraction(x) for x in row] for row in rows]
    if not a:return 0
    nr,nc=len(a),len(a[0]);pivot=0
    for col in range(nc):
        hit=next((r for r in range(pivot,nr) if a[r][col]),None)
        if hit is None:continue
        a[pivot],a[hit]=a[hit],a[pivot]
        z=a[pivot][col];a[pivot]=[x/z for x in a[pivot]]
        for r in range(pivot+1,nr):
            z=a[r][col]
            if z:a[r]=[x-z*y for x,y in zip(a[r],a[pivot])]
        pivot+=1
        if pivot==nr:break
    return pivot


def main():
    primary=json.loads(PRIMARY.read_text());prev=json.loads(PREV.read_text())
    full=json.loads(FULL.read_text());target=json.loads(TARGET.read_text())
    assert all(x["passed"] for x in (primary,prev,full,target))
    for name,digest in primary["input_sha256"].items():
        path=ROOT/name
        assert sha(path)==digest and json.loads(path.read_text())["passed"]
    for path in AUDITS:
        audit=json.loads(path.read_text());assert audit["passed"]
        producer=ROOT/next(name for name in audit["input_sha256"] if name.endswith("-raw.json"))
        assert audit["input_sha256"][str(producer.relative_to(ROOT))]==sha(producer)
        assert [e["raw_target_weight_columns"] for e in audit["entries"]]==[1197,2447,2447,4791,13602]
        assert all(e["all_rows_zero"] for e in audit["entries"])
    names=full["ordered_columns"]
    forced=[x["name"] for x in target["source_columns"]]
    assert forced==["q3-theta20-20100-copy1","q3-theta20-20100-copy3","q5-theta24-20100-s1"]
    indices=[names.index(name) for name in forced]
    results={}
    for branch in ("plus","minus"):
        K=prev["branches"][branch]["remaining_source_basis"]
        assert len(K)==11 and rank(K)==11
        projection=[[v[i] for v in K] for i in indices]
        assert rank(projection)==3
        N=primary["branches"][branch]["remaining_source_basis"]
        assert len(N)==8 and rank(N)==8 and rank(K+N)==11
        assert all(all(v[i]==0 for i in indices) for v in N)
        previous=prev["branches"][branch]["six_forced_source_coordinates"]
        previous_indices=[names.index(name) for name in previous]
        assert all(all(v[i]==0 for i in previous_indices) for v in N)
        results[branch]={"previous_rank":11,"h4_projection_rank":3,"remaining_rank":8}
    receipt={"schema":"p06-grade14-h4-necessary-independent-audit-v1",
             "passed":True,"primary_sha256":sha(PRIMARY),
             "independent_N3_row_sha256":{p.name:sha(p) for p in AUDITS},
             "branches":results,
             "scope":"Exact necessary 11 to 8 source-dimension reduction on the common physical84 input, with complete raw N3 correction rows independently replayed. Later heights and remaining eight directions are open."}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))


if __name__=="__main__":main()
