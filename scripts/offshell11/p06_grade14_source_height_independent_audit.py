#!/usr/bin/env python3
"""Independent grade14 regular-source first-height audit."""
import hashlib
import json
from collections import Counter
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
PRIMARY=P06/"actual-image-curvature-fourform-grade14-source-height-inventory.json"
FULL=P06/"actual-image-curvature-fourform-grade14-full20-rank.json"
GEO=P06/"actual-image-curvature-fourform-grade18-geometric-common-parameter-jets.json"
OUT=P06/"actual-image-curvature-fourform-grade14-source-height-independent-audit.json"


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    receipt=json.loads(PRIMARY.read_text());full=json.loads(FULL.read_text())
    old_geo=json.loads(GEO.read_text())
    assert receipt["passed"] and full["passed"] and old_geo["passed"]
    for name,digest in receipt["input_sha256"].items():assert sha(ROOT/name)==digest
    entries=receipt["ordered_columns"]
    assert [e["name"] for e in entries]==full["ordered_columns"]
    counts=Counter()
    for e in entries:
        name=e["name"]
        q=int(name[1]);theta=int(name.split("-theta")[1][:2]);d=32-theta
        assert theta==14+2*q and d%2==0
        offset=q-1-d//2
        allowed=[2*n+offset for n in range(d+1) if (n+offset)%2==0 and n+offset>=0]
        assert allowed
        h=e["first_height_lower_bound"]
        assert h>=min(allowed) and (h-min(allowed))%2==0
        if e["status"]=="boost lower bound":assert h==min(allowed)
        counts[h]+=1
    assert [counts[h] for h in (0,2,4,6,8)]==[1,5,3,6,5]
    old={e["name"]:e["lowest_h"] for e in old_geo["rows"]}
    for q in range(1,7):
        q14=q+2;theta=18+2*q
        label="00100" if q%2 else "00010"
        name=f"q{q14}-theta{theta}-{label}"
        oldname=f"q{q}-theta{theta}-{label}"
        h=next(e["first_height_lower_bound"] for e in entries if e["name"]==name)
        assert h==old[oldname]+2
        a=P06/f"actual-image-curvature-fourform-grade14-{name}-longitudinal.bin"
        b=P06/f"actual-image-curvature-fourform-grade18-{oldname}-longitudinal.bin"
        assert sha(a)==sha(b)
    result={"schema":"p06-grade14-source-height-independent-audit-v1",
            "passed":True,"primary_sha256":sha(PRIMARY),
            "counts":{str(h):counts[h] for h in (0,2,4,6,8)},
            "boost_formula":"theta=14+2q, d=32-theta, ord_s=(q-1+N-d/2)/2, h=N+2ord_s",
            "scope":"Independent arithmetic lower-bound and byte-identical six s-dressed geometric source check. Exact hook first heights rely on separately audited jet receipts. No selector compatibility inference."}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))


if __name__=="__main__":main()
