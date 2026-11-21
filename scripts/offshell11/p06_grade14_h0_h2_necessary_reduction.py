#!/usr/bin/env python3
"""Bind complete ambient first two selector-height gates for grade 14."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_grade18_geometric_stream_rank import nullspace,rref,primitive

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
FULL=P06/"actual-image-curvature-fourform-grade14-full20-rank.json"
H0=P06/"actual-image-curvature-fourform-grade14-q5-h0-selector-gate.json"
H0_AUDIT=P06/"actual-image-curvature-fourform-grade14-q5-h0-selector-independent-audit.json"
TARGET=P06/"actual-image-curvature-fourform-grade14-h2-five-source-target-rank.json"
TARGET_AUDIT=P06/"actual-image-curvature-fourform-grade14-h2-five-source-independent-audit.json"
N1=P06/"actual-image-selector-grade14-h2-n1-weight-row-shortcut.json"
N1_AUDIT=P06/"actual-image-selector-grade14-h2-n1-weight-row-independent-audit.json"
N1_FIRST=P06/"actual-image-selector-grade18-h4-n1-weight-row-shortcut.json"
CHAR=P06/"actual-image-selector-n1-ambient-total768-independent-character.json"
OUT=P06/"actual-image-curvature-fourform-grade14-h0-h2-necessary-reduction.json"


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    data={p.name:json.loads(p.read_text()) for p in (FULL,H0,H0_AUDIT,TARGET,TARGET_AUDIT,N1,N1_AUDIT,N1_FIRST,CHAR)}
    assert all(x["passed"] for x in data.values())
    full=data[FULL.name];h0=data[H0.name];target=data[TARGET.name]
    assert h0["row"]["value"]==3168000 and target["raw_target_rank"]==5
    assert target["raw_target_determinant"]==11780599316144218461913540090606387200000000
    expected=[24,63,63,135,351]
    selected=[(x["input"],x["output"]) for x in target["selected_rows"]]
    assert selected==[(54817,26898),(6169,5739),(46241,27058),(32389,26886),(32389,28566)]
    for i,(inp,out) in enumerate(selected):
        receipt=data[N1_FIRST.name] if i==0 else data[N1.name]
        rows=[e for e in receipt["entries"] if e["unit_input"]==inp and e["unit_output"]==out and "sector" in e]
        assert [x["target_weight_columns_scanned_until_first_hit"] for x in rows]==expected
        assert all(x["first_nonzero_raw_weight_basis"] is None for x in rows)
        controls=[e["unrestricted_physical_tensor_positive_control"] for e in receipt["entries"]
                  if e["unit_input"]==inp and e["unit_output"]==out and "unrestricted_physical_tensor_positive_control" in e]
        assert len(controls)==1 and controls[0]["exact_row"]!=["0","0"]
    assert data[CHAR.name]["total_multiplicity"]==20
    names=full["ordered_columns"]
    killed=["q5-theta24-30010"]+[x["name"] for x in target["source_columns"]]
    indices=[names.index(x) for x in killed]
    branches={}
    for branch in ("plus","minus"):
        K=full["branches"][branch]["C_integer_kernel_basis"]
        assert len(K)==17 and len(K[0])==20
        projection=[[v[i] for v in K] for i in indices]
        rank,_=rref(projection,17)
        assert len(rank)==6
        Z=nullspace(projection,17)
        assert len(Z)==11
        remaining=[primitive([sum(z[t]*K[t][j] for t in range(17)) for j in range(20)]) for z in Z]
        assert all(all(v[i]==0 for i in indices) for v in remaining)
        assert len(rref(remaining,20)[0])==11
        branches[branch]={"initial_C_kernel_dimension":17,"six_forced_source_coordinates":killed,
                          "forced_coordinate_projection_rank":6,"necessary_remaining_dimension":11,
                          "remaining_source_basis":remaining}
    receipt={"schema":"p06-grade14-h0-h2-necessary-reduction-v1","passed":True,
             "common_parameter":"A'=w1 wedge (v2 wedge v3 wedge v4), i_p A'=B/2",
             "selector_heights":"h0 q5 30010 has no negative-height preimage; h2 correction h1=N1,j0 is exhausted by the full ambient triple-Morita type768 raw weight space, 636 columns per selected row.",
             "target_h2_five_by_five_determinant":target["raw_target_determinant"],
             "ambient_N1_raw_rows_per_selected_target":636,
             "branches":branches,
             "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in (FULL,H0,H0_AUDIT,TARGET,TARGET_AUDIT,N1,N1_AUDIT,N1_FIRST,CHAR)},
             "scope":"Necessary selector reduction for the complete homogeneous grade14 strict regular-G4 constrained source family on common physical84 A': 17 source dimensions reduce to 11 after h0 and h2. The remaining 11 directions, including any nonnull-image-zero null jets, are not excluded. No cross-grade, image-only, singular-lift, changed-parent, or off-shell conclusion."}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))


if __name__=="__main__":main()
