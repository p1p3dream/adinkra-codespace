#!/usr/bin/env python3
"""Hash-bind independent three-row N7 replay to frozen producer scan."""
from hashlib import sha256
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
PROD=P06/"actual-image-curvature-fourform-grade10-corrected3-h8-n7-three-row-indexed-v1.json"
AUDIT=P06/"actual-image-curvature-fourform-grade10-corrected3-h8-three-rows-n7-ambient-independent-v1.json"
SCRIPT=ROOT/"scripts/offshell11/p06_grade10_corrected3_h8_n7_three_row_indexed_v1.py"
OUT=P06/"actual-image-curvature-fourform-grade10-corrected3-h8-n7-producer-binding-independent-v1.json"
assert not OUT.exists()
def sha(p):return sha256(p.read_bytes()).hexdigest()
p=json.loads(PROD.read_text());a=json.loads(AUDIT.read_text())
assert p["passed"] and a["passed"]
assert p["full_raw_target_weight_basis_zero"]
assert p["selected_rows"]==a["literal_rows"]==[[0,296],[1,3],[1,282]]
expected=[24770,47835,47835,91077,266226]
assert p["expected_sector_counts"]==a["per_sector_counts"]==expected
assert p["max_columns_per_sector"]>=max(expected)
assert [v["target_weight_columns_scanned_until_first_hit"] for v in p["entries"]]==expected
assert all(v["first_nonzero_raw_weight_basis"] is None for v in p["entries"])
assert a["complete_raw_target_weight_columns"]==sum(expected)==477743 and a["three_row_response_rank"]==0
for rel,h in p["input_sha256"].items():
 q=ROOT/rel;assert q.exists() and sha(q)==h
result={"schema":"p06-grade10-corrected3-h8-n7-producer-binding-independent-v1","passed":True,
 "scope":"Immutable producer/independent N7 three-literal-row full raw type768 sector-count, PBW-state/source-file and zero-response binding. The independent physical/Morita/Chevalley scan and unrestricted W7 controls are separate receipts. No selector conclusion by itself.",
 "literal_rows":p["selected_rows"],"per_sector_counts":expected,"total_raw_columns":sum(expected),
 "input_sha256":{str(q.relative_to(ROOT)):sha(q) for q in (PROD,AUDIT,SCRIPT)}}
OUT.write_text(json.dumps(result,sort_keys=True,separators=(",",":"))+"\n")
print(OUT,sha(OUT))
