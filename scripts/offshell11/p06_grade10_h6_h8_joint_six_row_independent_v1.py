#!/usr/bin/env python3
"""Independent exact replay of the corrected six-row sequential gate."""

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


def rank(rows):
    if not rows: return 0
    a = [[Fraction(x) for x in row] for row in rows]
    piv = 0
    for c in range(len(a[0])):
        k = next((i for i in range(piv,len(a)) if a[i][c]),None)
        if k is None: continue
        a[k],a[piv]=a[piv],a[k]
        q=a[piv][c]
        a[piv]=[x/q for x in a[piv]]
        for i in range(len(a)):
            if i != piv and a[i][c]:
                q=a[i][c]
                a[i]=[x-q*y for x,y in zip(a[i],a[piv])]
        piv += 1
        if piv == len(a): break
    return piv


producer = get("actual-image-curvature-fourform-grade10-h6-h8-corrected-joint-six-row-binder-v1.json", "69cc2d68decc2565b71c514408e644fbfc1e2db5fd289d358be04ce5b29165c2")
h6base = get("actual-image-curvature-fourform-grade10-h6-corrected-three-row-necessary-binder-v1.json", "84002102cf62cd9b8397dbb41f81cd6590f7aeb6d1b92b4c47b71f91a9e0cd0d")
h6extra = get("actual-image-curvature-fourform-grade10-h6-row0-578-necessary-independent-v1.json", "713e909c35b3aacdfbc51969b4d26333e1d1ae93935770a53b4212344a41c8e6")
h8 = get("actual-image-curvature-fourform-grade10-h8-corrected-post-h6-five-row-independent-v1.json", "c540666d556e9b7eca5f9d5dbbb59ac4cc29ef2b6157ada88c0af7150a847f7d")
assert producer["h6_literal_row"] == [0,578]
assert producer["h6_source_indices"] == [4,5,6,7,22,23,32]
assert producer["h6_raw_source_row"] == [h6extra["raw_full38_row"][i] for i in producer["h6_source_indices"]]
assert producer["h8_literal_rows"] == h8["selected_rows"]
assert producer["ambient_h5_raw_columns_per_row"] == {"N1":636,"N3":24484,"N5":186679}
assert producer["ambient_h7_raw_columns_per_row"] == {"1":636,"3":24484,"5":186679,"7":477743}
for path,digest in producer["input_sha256"].items():
    assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest() == digest, path
indices = h8["nine_source_indices"]
raw_h8 = h8["nine_source_raw_target_matrix"]
raw_h6 = h6extra["raw_full38_row"]
assert len(raw_h8) == 5
checks = {}
for sign in ("plus","minus"):
    basis = [[Fraction(x) for x in v] for v in h6base["branches"][sign]["corrected_full38_source_basis"]]
    assert len(basis) == rank(basis) == 22
    rows = [[sum(Fraction(x)*v for x,v in zip(raw_h6,b)) for b in basis]]
    rows += [[sum(Fraction(r[k])*b[indices[k]] for k in range(9)) for b in basis] for r in raw_h8]
    assert rank(rows[:1]) == 1
    assert rank(rows[1:]) == 5
    assert rank(rows) == 6
    h6_kernel = [[Fraction(x) for x in v] for v in h6extra["branches"][sign]["corrected21_full38_source_basis"]]
    assert len(h6_kernel) == rank(h6_kernel) == 21
    assert rank(basis+h6_kernel) == 22
    h8_on_h6 = [[sum(Fraction(r[k])*v[indices[k]] for k in range(9)) for v in h6_kernel] for r in raw_h8]
    assert rank(h8_on_h6) == 5
    saved = [[Fraction(x) for x in v] for v in producer["branches"][sign]["corrected_full38_source_basis"]]
    assert len(saved) == rank(saved) == 16
    assert rank(basis+saved) == 22
    assert all(sum(Fraction(x)*v for x,v in zip(raw_h6,b)) == 0 for b in saved)
    assert all(sum(Fraction(r[k])*b[indices[k]] for k in range(9)) == 0 for r in raw_h8 for b in saved)
    assert rank(h6_kernel+saved) == 21
    checks[sign] = {"h6_row_rank":1,"h8_row_rank_on_h6_kernel":5,
                    "joint_row_rank":6,"remaining_source_dimension":16,
                    "saved_basis_independent_and_in_parent_span":True}

result = {
    "schema":"p06-grade10-h6-h8-corrected-joint-six-row-independent-v1",
    "passed":True,
    "scope":"Independent exact six-row rank and kernel replay on the corrected h6 22D basis. The h6 extra literal row has complete independently scanned N1/N3/N5 h5 zeros; the five h8 rows have complete independently scanned N1/N3/N5/N7 h7 zeros. Both source transports are independently audited. Necessary selected rows only; no complete grade10 selector or family verdict.",
    "branch_checks":checks,
    "h6_literal_row":[0,578],"h8_literal_rows":h8["selected_rows"],
    "producer_sha256":"69cc2d68decc2565b71c514408e644fbfc1e2db5fd289d358be04ce5b29165c2",
    "h6_extra_independent_sha256":"713e909c35b3aacdfbc51969b4d26333e1d1ae93935770a53b4212344a41c8e6",
    "h8_five_row_independent_sha256":"c540666d556e9b7eca5f9d5dbbb59ac4cc29ef2b6157ada88c0af7150a847f7d",
}
out=D/"actual-image-curvature-fourform-grade10-h6-h8-corrected-joint-six-row-independent-v1.json"
out.write_text(json.dumps(result,sort_keys=True,separators=(",",":"))+"\n")
print(out,hashlib.sha256(out.read_bytes()).hexdigest())
