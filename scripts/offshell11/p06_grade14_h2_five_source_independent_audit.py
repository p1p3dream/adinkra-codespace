#!/usr/bin/env python3
"""Independent common-A' five-source h2 target and C-kernel projection replay."""

from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

import numpy as np

import p06_grade14_q5_h0_independent_audit as source
import p06_grade20_common_parameter_independent_audit as rotor
import p06_grade20_q1_h3_selector_independent_audit as action
import p06_grade24_h3_f1_probe as pbw
from p06_grade14_partial11_independent_audit import exact_kernel

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"docs/11d-offshell-work/P06"
PRIMARY=BASE/"actual-image-curvature-fourform-grade14-h2-five-source-target-rank.json"
JETS=BASE/"actual-image-curvature-fourform-grade14-first-hook-common-jets.json"
OLD=BASE/"actual-image-curvature-fourform-grade18-hook-common-parameter-jets.json"
FULL=BASE/"actual-image-curvature-fourform-grade14-full20-rank.json"
OUT=BASE/"actual-image-curvature-fourform-grade14-h2-five-source-independent-audit.json"
ROWS=((54817,26898),(6169,5739),(46241,27058),(32389,26886),(32389,28566))


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def bareiss(matrix):
    a=[row[:] for row in matrix];n=len(a);d=1;prior=1
    for k in range(n-1):
        pos=next((i for i in range(k,n) if a[i][k]),None)
        assert pos is not None
        if pos!=k:a[k],a[pos]=a[pos],a[k];d=-d
        pivot=a[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n):
                z=a[i][j]*pivot-a[i][k]*a[k][j]
                assert z%prior==0
                a[i][j]=z//prior
        for i in range(k+1,n):a[i][k]=0
        prior=pivot
    return d*a[-1][-1]


def main():
    p=json.loads(PRIMARY.read_text());jets=json.loads(JETS.read_text())
    old=json.loads(OLD.read_text());full=json.loads(FULL.read_text())
    raw=pbw.GAMMA.read_bytes()
    g=np.array(struct.unpack_from("<11264h",raw,72),dtype=np.int64).reshape(11,32,32)
    forward=np.eye(32,dtype=np.int64)+g[0]@(g[1]+g[6])
    units=[];names=[];split_terms=[]
    for e in jets["entries"][1:]:
        block=next(x for x in e["blocks"] if x["height"]==2)
        assert block["N"]==2 and block["s_order"]==0
        split=source.parse(ROOT/block["payload"],b"P06H14J1")
        unit=rotor.exterior(split,forward,32)
        assert len(unit)==next(x["unit_numerator_terms"] for x in p["source_columns"] if x["name"]==e["name"])
        units.append(unit);names.append(e["name"]);split_terms.append(len(split))
    q6=next(x for x in old["entries"] if x["label"]=="q4-20010")
    block=next(x for x in q6["blocks"] if x["height"]==0)
    split=source.parse(ROOT/block["split_payload"],b"P06H18J1")
    unit=rotor.exterior(split,forward,8)
    assert len(unit)==2176
    units.append(unit);names.append("q6-theta26-20010-s1");split_terms.append(len(split))
    assert names==[x["name"] for x in p["source_columns"]]
    archive=pbw.load_pbw()
    outputs={}
    for inp,_ in ROWS:
        if inp not in outputs:
            outputs[inp]=[action.run(sorted(unit.items()),inp,archive)[1] for unit in units]
    matrix=[[outputs[inp][j].get(out,0) for j in range(5)] for inp,out in ROWS]
    assert matrix==[x["values"] for x in p["selected_rows"]]
    det=bareiss(matrix)
    assert det==p["raw_target_determinant"]
    indices=[full["ordered_columns"].index(name) for name in names]
    kernel_projection={}
    for branch in ("plus","minus"):
        projected=[[v[i] for i in indices] for v in full["branches"][branch]["C_integer_kernel_basis"]]
        rank,_=exact_kernel(projected,5)
        assert rank==5
        kernel_projection[branch]=rank
    # Source-height audit: q4 four hooks start h2 in JETS. The q6 column
    # is exactly s times old grade18 q4 h0, hence h2. The other q5
    # 20100 channel is s times old grade18 q3 h2, hence h4.
    q3=next(x for x in old["entries"] if x["label"]=="q3-20100")
    assert min(b["height"] for b in q3["blocks"])==2
    assert min(b["height"] for b in q6["blocks"])==0
    report={"schema":"p06-grade14-h2-five-source-independent-audit-v1",
            "passed":True,"bindings":{str(x.relative_to(ROOT)):sha(x) for x in
                                    (PRIMARY,JETS,OLD,FULL,pbw.PBW,pbw.GAMMA)},
            "source_names":names,"split_terms":split_terms,
            "unit_numerator_terms":[len(x) for x in units],
            "selected_rows":matrix,"exact_determinant":str(det),
            "C_kernel_projection_ranks":kernel_projection,
            "scope":"Independent raw h2 right-Q then source then left-F target rank on four primitive q4 hooks plus s-dressed q6 hook on one common A'. The q4 unit sources carry rotor numerator scale32, q6 is normalized at scale1; rank is invariant under those nonzero column scales. No h1 ambient correction analysis or selector exclusion."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"receipt":str(OUT.relative_to(ROOT)),"sha256":sha(OUT),"determinant":str(det)}))


if __name__=="__main__":main()
