#!/usr/bin/env python3
"""Bind grade-14 h4 target and complete ambient h3 correction zero rows."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_grade18_geometric_stream_rank import nullspace,rref,primitive

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
FULL=P06/"actual-image-curvature-fourform-grade14-full20-rank.json"
PREV=P06/"actual-image-curvature-fourform-grade14-h0-h2-necessary-reduction.json"
TARGET=P06/"actual-image-curvature-fourform-grade14-h4-three-source-target-rank.json"
TARGET_AUDIT=P06/"actual-image-curvature-fourform-grade14-h4-three-source-independent-audit.json"
N3_FIRST=P06/"actual-image-selector-grade18-h4-n3-first-row-shortcut.json"
N3_FIRST_AUDIT=P06/"actual-image-selector-grade18-h4-n3-first-row-independent-audit.json"
N3_SECOND=P06/"actual-image-selector-grade14-h4-n3-first-raw.json"
N3_THIRD=P06/"actual-image-selector-grade14-h4-n3-second-raw.json"
N3_CONTROL=P06/"actual-image-selector-grade14-h4-n3-native-independent-controls.json"
N1_FIRST=P06/"actual-image-selector-grade18-h4-n1-weight-row-shortcut.json"
N1_OTHER=P06/"actual-image-selector-grade14-h2-n1-weight-row-shortcut.json"
CHAR=P06/"actual-image-selector-n3-ambient-total768-independent-character.json"
OUT=P06/"actual-image-curvature-fourform-grade14-h4-necessary-reduction.json"


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    paths=(FULL,PREV,TARGET,TARGET_AUDIT,N3_FIRST,N3_FIRST_AUDIT,N3_SECOND,N3_THIRD,
           N3_CONTROL,N1_FIRST,N1_OTHER,CHAR)
    data={p.name:json.loads(p.read_text()) for p in paths}
    assert all(x["passed"] for x in data.values())
    full=data[FULL.name];prev=data[PREV.name];target=data[TARGET.name]
    assert target["raw_target_rank"]==3
    assert target["raw_target_determinant"]==1188491092580892672000000
    selected=[(x["input"],x["output"]) for x in target["selected_rows"]]
    assert selected==[(54817,26898),(6169,5739),(46241,27058)]
    expected=[1197,2447,2447,4791,13602]
    for i,(inp,out) in enumerate(selected):
        n3=data[(N3_FIRST,N3_SECOND,N3_THIRD)[i].name]
        rows=[x for x in n3["entries"] if x["unit_input"]==inp and x["unit_output"]==out and "sector" in x]
        assert [x["target_weight_columns_scanned_until_first_hit"] for x in rows]==expected
        assert all(x["first_nonzero_raw_weight_basis"] is None for x in rows)
        n1=data[(N1_FIRST if i==0 else N1_OTHER).name]
        rows=[x for x in n1["entries"] if x["unit_input"]==inp and x["unit_output"]==out and "sector" in x]
        assert len(rows)==5 and all(x["first_nonzero_raw_weight_basis"] is None for x in rows)
    controls=data[N3_CONTROL.name]
    assert controls["passed"]
    assert data[CHAR.name]["total_type768_multiplicity"]==140
    names=full["ordered_columns"]
    indices=[names.index(x["name"]) for x in target["source_columns"]]
    assert indices==[11,12,13]
    branches={}
    for branch in ("plus","minus"):
        K=prev["branches"][branch]["remaining_source_basis"]
        assert len(K)==11
        projection=[[v[i] for v in K] for i in indices]
        piv,_=rref(projection,11)
        assert len(piv)==3
        Z=nullspace(projection,11)
        assert len(Z)==8
        remaining=[primitive([sum(z[t]*K[t][j] for t in range(11)) for j in range(20)]) for z in Z]
        assert all(all(v[i]==0 for i in indices) for v in remaining)
        assert len(rref(remaining,20)[0])==8
        branches[branch]={"after_h0_h2_dimension":11,"three_forced_source_coordinates":[names[i] for i in indices],
                          "forced_coordinate_projection_rank":3,"necessary_remaining_dimension":8,
                          "remaining_source_basis":remaining}
    receipt={"schema":"p06-grade14-h4-necessary-reduction-v1","passed":True,
             "common_parameter":"A'=w1 wedge (v2 wedge v3 wedge v4), i_p A'=B/2",
             "selector_height":"At h4 the complete regular correction h3 has N3,j0 or s*N1,j1. All three selected rows vanish on the complete raw target-weight basis in both sectors, independent of C_sigma and null-DVR liftability.",
             "target_h4_three_by_three_determinant":target["raw_target_determinant"],
             "ambient_N3_raw_rows_per_selected_target":sum(expected),
             "branches":branches,
             "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in paths},
             "scope":"Necessary selector reduction for homogeneous grade14 strict regular-G4 constrained sources on common physical84 A': 11 source dimensions after h0/h2 reduce to 8 after h4. This is conditional on complete raw N3 row receipts and independent review; higher heights, cross-grade, image-only, singular/pole, changed-parent and off-shell questions remain open."}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))


if __name__=="__main__":main()
