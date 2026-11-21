#!/usr/bin/env python3
"""Bind a corrected h6 literal row to complete h5 ambient audits."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
D = ROOT / "docs/11d-offshell-work/P06"


def get(name, expected):
    p = D / name
    raw = p.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == expected
    j = json.loads(raw)
    assert j["passed"]
    return j


raw = get("actual-image-curvature-fourform-grade10-h6-row0-578-dressed-independent-v1.json", "4c72ebeafc5e26a2a6ef925c9f6861fb85b4020675e12b51bf8b790517f65e06")
h6 = get("actual-image-curvature-fourform-grade10-h6-corrected-three-row-necessary-binder-v1.json", "84002102cf62cd9b8397dbb41f81cd6590f7aeb6d1b92b4c47b71f91a9e0cd0d")
ambient_names = [
    (1, "actual-image-curvature-fourform-grade10-h6-nine-row-n1-ambient-independent-v2.json", "7696d19476301c8d507f2f8c387d24a3edc1fe0df4ac3cc06cb64e581cd3470e", 636),
    (3, "actual-image-curvature-fourform-grade10-h6-nine-row-n3-ambient-independent-v2.json", "e51a349d24d552000d6c883fc1252489ac67d17816b6a31bc4c09a79901aa542", 24484),
    (5, "actual-image-curvature-fourform-grade10-h6-nine-row-n5-ambient-independent-v3.json", "5c417eecc87a145a70103021dddaba198f38792ab673e48d8caa7eb29b979a9c", 186679),
]
for n, name, digest, count in ambient_names:
    audit = get(name, digest)
    assert audit["radical_degree"] == n
    assert audit["complete_raw_target_weight_columns"] == count
    assert audit["nine_row_response_rank"] == 0
    assert [0, 578] in audit["literal_rows"]
controls = get("actual-image-curvature-fourform-grade10-h6-nine-row-controls-independent-v1.json", "3915f587d5501a1613b1b7a21c0976dfdc89f380c8fa61143a96d1f5e9deb103")
assert len(controls["controls"]) == 3
assert all(any(Fraction(x[0]) for x in c["nine_literal_row_values"]) for c in controls["controls"])
assert all(any(Fraction(x[0]) for x in c["one_record_doubling_delta"]) for c in controls["controls"])

row = raw["full38_source_row"]
assert len(row) == 38
assert [row[i] for i in [4,5,6,7,22,23,32]] == [324403200,-72483840,3690086400,-3811737600,-12080640,-158822400,12080640]
branches = {}
for sign in ["plus","minus"]:
    basis = [[Fraction(x) for x in v] for v in h6["branches"][sign]["corrected_full38_source_basis"]]
    assert len(basis) == 22
    response = [sum(Fraction(x)*a for x,a in zip(row,v)) for v in basis]
    assert [str(x) for x in response] == raw["corrected22_responses"][sign]
    pivot = next(i for i,x in enumerate(response) if x)
    kernel = []
    for j in range(22):
        if j == pivot: continue
        vector = [basis[j][k] - response[j]/response[pivot]*basis[pivot][k] for k in range(38)]
        assert sum(Fraction(x)*v for x,v in zip(row,vector)) == 0
        kernel.append(vector)
    assert len(kernel) == 21
    branches[sign] = {"pivot_basis_index":pivot,"pivot_response":str(response[pivot]),
                      "necessary_dimension_after_row":21,
                      "corrected21_full38_source_basis":[[str(x) for x in v] for v in kernel]}

result = {
    "schema":"p06-grade10-h6-row0-578-necessary-independent-v1",
    "passed":True,
    "scope":"One literal correction-clean h6 row on the corrected post-three-row 22D source basis gives an additional necessary 22-to-21 reduction in both signs. Complete h5 N1/N3/N5 same-row raw columns and positive unrestricted mutations are independently bound. No later h8 or complete selector claim.",
    "literal_row":[0,578],"raw_full38_row":row,"branches":branches,
    "ambient_h5_complete_columns":{"N1":636,"N3":24484,"N5":186679},
    "bindings":{str((D/name).relative_to(ROOT)):digest for _,name,digest,_ in ambient_names},
    "raw_independent_sha256":"4c72ebeafc5e26a2a6ef925c9f6861fb85b4020675e12b51bf8b790517f65e06",
    "controls_independent_sha256":"3915f587d5501a1613b1b7a21c0976dfdc89f380c8fa61143a96d1f5e9deb103",
}
out = D / "actual-image-curvature-fourform-grade10-h6-row0-578-necessary-independent-v1.json"
out.write_text(json.dumps(result,sort_keys=True,separators=(",",":"))+"\n")
print(out,hashlib.sha256(out.read_bytes()).hexdigest())
