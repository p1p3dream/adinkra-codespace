#!/usr/bin/env python3
"""Finite first-height lower bounds for all twenty regular grade-14 channels."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
FULL=P06/"actual-image-curvature-fourform-grade14-full20-rank.json"
MAN=P06/"actual-image-curvature-fourform-grade14-regular-source-manifest.json"
GEO=P06/"actual-image-curvature-fourform-grade18-geometric-common-parameter-jets.json"
HOOK=P06/"actual-image-curvature-fourform-grade18-hook-common-parameter-jets.json"
FIRST=P06/"actual-image-curvature-fourform-grade14-first-hook-common-jets.json"
Q3=P06/"actual-image-curvature-fourform-grade14-q3-h4-filtered-jets.json"
OUT=P06/"actual-image-curvature-fourform-grade14-source-height-inventory.json"


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    full=json.loads(FULL.read_text());man=json.loads(MAN.read_text())
    geo=json.loads(GEO.read_text());hook=json.loads(HOOK.read_text())
    first=json.loads(FIRST.read_text());q3=json.loads(Q3.read_text())
    assert all(x["passed"] for x in (full,man,geo,hook,first,q3))
    names=full["ordered_columns"];assert len(names)==20
    bounds={
        "q1-theta16-00100":(8,"boost lower bound"),
        "q1-theta16-00100-copy1":(8,"boost lower bound"),
        "q2-theta18-00010":(6,"boost lower bound"),
        "q2-theta18-00010-copy1":(6,"boost lower bound"),
        "q2-theta18-10100":(6,"boost lower bound"),
        "q3-theta20-20100-copy1":(4,"exact filtered split jet"),
        "q3-theta20-20100-copy3":(4,"exact filtered split jet"),
        "q3-theta20-00100":(8,"grade18 q1 geometric first h6 plus one s"),
        "q4-theta22-20010-copy1":(2,"exact split jet"),
        "q4-theta22-20010-copy2":(2,"exact split jet"),
        "q4-theta22-20010-copy3":(2,"exact split jet"),
        "q4-theta22-30100":(2,"exact split jet"),
        "q4-theta22-00010":(6,"grade18 q2 geometric first h4 plus one s"),
        "q5-theta24-30010":(0,"exact split jet"),
        "q5-theta24-20100-s1":(4,"grade18 q3 hook first h2 plus one s"),
        "q5-theta24-00100":(8,"grade18 q3 geometric first h6 plus one s"),
        "q6-theta26-20010-s1":(2,"grade18 q4 hook first h0 plus one s"),
        "q6-theta26-00010":(6,"grade18 q4 geometric first h4 plus one s"),
        "q7-theta28-00100":(8,"grade18 q5 geometric first h6 plus one s"),
        "q8-theta30-00010":(6,"grade18 q6 geometric first h4 plus one s"),
    }
    assert set(bounds)==set(names)
    for name,(bound,reason) in bounds.items():
        q=int(name[1]);theta=14+2*q;d=32-theta
        assert theta-2*q==14 and d%2==0
        offset=q-1-d//2
        n_min=max(0,-offset)
        if (n_min+offset)%2:n_min+=1
        generic_min=2*n_min+offset
        assert bound>=generic_min and (bound-generic_min)%2==0
    old_geo={x["name"]:x["lowest_h"] for x in geo["rows"]}
    assert {k:old_geo[k] for k in ("q1-theta20-00100","q2-theta22-00010",
                                    "q3-theta24-00100","q4-theta26-00010",
                                    "q5-theta28-00100","q6-theta30-00010")}=={
        "q1-theta20-00100":6,"q2-theta22-00010":4,"q3-theta24-00100":6,
        "q4-theta26-00010":4,"q5-theta28-00100":6,"q6-theta30-00010":4}
    for q14,q18,theta,label in ((3,1,20,"00100"),(4,2,22,"00010"),(5,3,24,"00100"),
                                (6,4,26,"00010"),(7,5,28,"00100"),(8,6,30,"00010")):
        a=P06/f"actual-image-curvature-fourform-grade14-q{q14}-theta{theta}-{label}-longitudinal.bin"
        b=P06/f"actual-image-curvature-fourform-grade18-q{q18}-theta{theta}-{label}-longitudinal.bin"
        assert sha(a)==sha(b)
    first_min={x["name"]:x["lowest_height"] for x in first["entries"]}
    assert all(bounds[name][0]==h for name,h in first_min.items())
    assert [x["copy"] for x in q3["entries"]]==[1,3]
    by_height={str(h):[name for name in names if bounds[name][0]==h] for h in (0,2,4,6,8)}
    assert [len(by_height[str(h)]) for h in (0,2,4,6,8)]==[1,5,3,6,5]
    receipt={"schema":"p06-grade14-source-height-inventory-v1","passed":True,
             "parameter":"A'=w1 wedge B, B=v2 wedge v3 wedge v4, p=v1+s w1",
             "height_formula":"At grade14, theta=14+2q and formal degree d=32-theta. For radical degree N, ord_s=(q-1+N-d/2)/2 and h=N+2 ord_s. Nonnegative integral ord_s gives the generic lower bound; each extra explicit s raises h by two.",
             "ordered_columns":[{"name":name,"first_height_lower_bound":bounds[name][0],"status":bounds[name][1]} for name in names],
             "by_first_height_lower_bound":by_height,
             "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in (FULL,MAN,GEO,HOOK,FIRST,Q3)},
             "scope":"Complete grade14 regular-source first-height lower-bound inventory. q1/q2 entries use lower bounds rather than exact jets; all other entries use saved exact split jets or byte-identical s-dressed grade18 sources. It does not test Fhat, C_sigma correction, or selector compatibility."}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),[len(by_height[str(h)]) for h in (0,2,4,6,8)])


if __name__=="__main__":main()
