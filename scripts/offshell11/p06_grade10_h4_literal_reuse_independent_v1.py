#!/usr/bin/env python3
"""Certify basis-independent reuse of six grade-ten h4 literal rows."""
from __future__ import annotations
import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
OUT=P06/"actual-image-curvature-fourform-grade10-h4-six-literal-row-reuse-independent-v1.json"
assert not OUT.exists()
def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()

names=[
 "actual-image-curvature-fourform-grade10-selected8-h4-input0-fulloutput-v1.json",
 "actual-image-curvature-fourform-grade10-selected8-h4-fulloutput-independent-v1.json",
 "actual-image-curvature-fourform-grade10-selected8-h4-six-row-n1-ambient-independent-v1.json",
 "actual-image-curvature-fourform-grade10-selected8-h4-six-row-n3-ambient-independent-v1.json",
 "actual-image-curvature-fourform-grade10-selected8-h4-six-row-controls-independent-v1.json",
]
paths=[P06/n for n in names]
producer,source,n1,n3,controls=[json.loads(p.read_text()) for p in paths]
assert all(d["passed"] for d in (producer,source,n1,n3,controls))
rows=[[0,x] for x in (872,920,962,1976,2018,2996)]
assert n1["literal_rows"]==n3["literal_rows"]==rows
assert n1["complete_raw_target_weight_columns"]==636
assert n3["complete_raw_target_weight_columns"]==24484
assert n1["six_row_response_rank"]==n3["six_row_response_rank"]==0
assert len(source["channels"])==11
assert [c["source_index"] for c in source["channels"]]==list(range(10,16))+list(range(26,30))+[34]
for sign in ("plus","minus"):
    assert source["branches"][sign]["raw_rank_on_selected8"]==6
assert len(controls["controls"])==2
assert all(any(any(int(__import__('fractions').Fraction(x)) for x in pair)
               for pair in e["six_literal_row_values"]) for e in controls["controls"])
scripts=[ROOT/"scripts/offshell11/p06_grade10_selected8_h4_fulloutput_independent_v1.py",
         ROOT/"scripts/offshell11/p06_grade10_selected8_h4_six_row_ambient_independent_v1.py"]
source_script=scripts[0].read_text()
assert "channel_values.append" in source_script and "output[26898] == calibrated" in source_script
assert "rows == expected" in source_script
receipt={"schema":"p06-grade10-h4-six-literal-row-reuse-independent-v1","passed":True,
 "literal_rows":rows,"source_indices":[c["source_index"] for c in source["channels"]],
 "complete_h3_raw_columns":{"N1":636,"N3":24484},
 "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in paths+scripts},
 "scope":"The archived independent source auditor reconstructs all11 h4 unit columns and six literal full-PBW row values before its historical selected8 projection. The separate complete N1/N3 ambient scans depend only on literal rows, not a source basis. These arithmetic facts may be reused on a new source plane; rank on that plane must be recomputed separately."}
OUT.write_text(json.dumps(receipt,sort_keys=True,separators=(",",":"))+"\n")
print(OUT,sha(OUT))
