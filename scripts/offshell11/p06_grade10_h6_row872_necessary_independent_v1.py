#!/usr/bin/env python3
"""Bind independent seven-source and complete h5 ambient row0-to872 audits."""
from __future__ import annotations

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade10-h6-row0-872-necessary-independent-v1.json"
assert not OUT.exists()

def sha(path):
    return sha256(path.read_bytes()).hexdigest()

names = [
    "actual-image-curvature-fourform-grade10-h6-row0-872-corrected16-preflight-v1.json",
    "actual-image-curvature-fourform-grade10-h6-h8-corrected-joint-six-row-binder-v1.json",
    "actual-image-curvature-fourform-grade10-h6-h8-corrected-joint-six-row-independent-v1.json",
    "actual-image-curvature-fourform-grade10-h6-row0-872-source-independent-v1.json",
    "actual-image-curvature-fourform-grade10-h6-row0-872-n1-ambient-independent-v1.json",
    "actual-image-curvature-fourform-grade10-h6-row0-872-n3-ambient-independent-v1.json",
    "actual-image-curvature-fourform-grade10-h6-row0-872-n5-ambient-independent-v1.json",
    "actual-image-curvature-fourform-grade10-h6-row0-872-controls-independent-v1.json",
]
paths = [BASE / name for name in names]
producer, baseline, baseline_ind, source, n1, n3, n5, controls = [json.loads(p.read_text()) for p in paths]
assert all(item["passed"] for item in (producer, baseline, baseline_ind, source, n1, n3, n5, controls))
assert baseline_ind["producer_sha256"] == sha(paths[1])
assert source["seven_source_values"] == producer["full_seven_source_row"]
assert source["source_indices"] == producer["source_indices"] == [4,5,6,7,22,23,32]
assert source["pbw_reverse"] == {"872":660}
for degree, receipt, total in ((1,n1,636),(3,n3,24484),(5,n5,186679)):
    assert receipt["radical_degree"] == degree
    assert receipt["complete_raw_target_weight_columns"] == total
    assert [0,872] in receipt["literal_rows"]
    assert receipt["nine_row_response_rank"] == 0
assert len(controls["controls"]) == 3
for entry, degree in zip(controls["controls"],(1,3,5)):
    assert len(entry["radical_word"]) == degree
    assert entry["physical_left_right"] == [2,52]
    assert Fraction(entry["nine_literal_row_values"][1][0]) != 0
    assert entry["nine_literal_row_values"] == entry["one_record_doubling_delta"]

indices=source["source_indices"]
values=source["seven_source_values"]
branches={}
for sign in ("plus","minus"):
    prior = [[Fraction(x) for x in row] for row in baseline["branches"][sign]["corrected_full38_source_basis"]]
    assert len(prior)==16 and all(len(v)==38 for v in prior)
    response = [sum(values[k]*row[indices[k]] for k in range(7)) for row in prior]
    assert [str(x) for x in response] == source["branches"][sign]["response_on_corrected16"]
    pivot = next(k for k,x in enumerate(response) if x)
    remaining=[]
    for k in range(16):
        if k==pivot: continue
        vector=[prior[k][i] - response[k]/response[pivot]*prior[pivot][i] for i in range(38)]
        assert sum(values[j]*vector[indices[j]] for j in range(7)) == 0
        remaining.append(vector)
    # The free coordinates of the original independent 16D basis remain unit
    # on all nonpivot vectors, proving independence of these 15 vectors.
    assert len(remaining)==15
    # Cross-check producer's potentially different nullspace basis by mutual
    # 16-coordinate spans, rather than assuming a canonical basis convention.
    expected=[[Fraction(x) for x in row] for row in producer["branches"][sign]["conditional_full38_source_basis"]]
    assert len(expected)==15
    def rank(rows):
        pivots={}
        for original in rows:
            row=list(original)
            for p in sorted(pivots):
                if row[p]:
                    factor=row[p]
                    row=[a-factor*b for a,b in zip(row,pivots[p])]
            p=next((i for i,x in enumerate(row) if x),None)
            if p is not None:
                factor=row[p]
                pivots[p]=[x/factor for x in row]
        return len(pivots)
    assert rank(prior)==16 and rank(remaining)==rank(expected)==rank(remaining+expected)==15
    assert any(response) and producer["branches"][sign]["row_rank"]==1
    branches[sign]={"prior_dimension":16,"literal_row_rank":1,"necessary_dimension":15,
                    "pivot_prior_basis_index":pivot,"pivot_response":str(response[pivot]),
                    "independent_response":[str(x) for x in response],
                    "independent_kernel_basis":[[str(x) for x in row] for row in remaining]}

receipt={"schema":"p06-grade10-h6-row0-872-necessary-independent-v1","passed":True,
         "scope":"Independent direct seven-source raw target, complete same-row h5 raw type768 N1/N3/N5 zeros, unrestricted nonzero W1/W3/W5 mutation controls, and exact rank-one projection on previously certified corrected16 source plane. Necessary selected-row 16-to-15 bound only; no full selector or parent-class verdict.",
         "literal_row":[0,872],"source_indices":indices,"seven_source_values":values,
         "complete_ambient_raw_columns":636+24484+186679,"branches":branches,
         "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in paths}}
OUT.write_text(json.dumps(receipt,sort_keys=True,separators=(",",":"))+"\n")
print(OUT,sha(OUT))
