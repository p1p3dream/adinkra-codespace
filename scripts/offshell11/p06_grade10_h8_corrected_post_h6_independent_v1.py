#!/usr/bin/env python3
"""Independent source-path and exact rank audit of corrected h8 five-row gate."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import p06_grade24_h3_f1_probe as fock

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def get(name, digest):
    p = BASE / name
    assert sha(p) == digest, (name, sha(p))
    j = json.loads(p.read_text())
    assert j["passed"]
    return j


def rank(rows):
    if not rows:
        return 0
    a = [[Fraction(x) for x in row] for row in rows]
    n = len(a[0])
    piv = 0
    for col in range(n):
        r = next((i for i in range(piv, len(a)) if a[i][col]), None)
        if r is None:
            continue
        a[piv], a[r] = a[r], a[piv]
        q = a[piv][col]
        a[piv] = [x / q for x in a[piv]]
        for i in range(len(a)):
            if i != piv and a[i][col]:
                q = a[i][col]
                a[i] = [x - q*y for x,y in zip(a[i],a[piv])]
        piv += 1
        if piv == len(a):
            break
    return piv


producer = get("actual-image-curvature-fourform-grade10-h8-corrected-post-h6-five-row-binder-v1.json", "d7402c64464973e9cefc9c5cbeb6360897c9b32ed8d36131de0654bf341016f2")
h6 = get("actual-image-curvature-fourform-grade10-h6-corrected-three-row-necessary-binder-v1.json", "84002102cf62cd9b8397dbb41f81cd6590f7aeb6d1b92b4c47b71f91a9e0cd0d")
raw = get("actual-image-curvature-fourform-grade10-h8-five-row-raw-independent-audit-v2.json", "fdf5be0758d042b979525537884ef650c58f0f1a12ad9b94160a73a8b2e29b08")
q2a = get("actual-image-curvature-fourform-grade10-h8-q2-dual-independent-audit-v1.json", "c186532a846e6ed92798a9bc7264f70e17f1afe3cae2cf54dd84165fced82c0f")
q2b = get("actual-image-curvature-fourform-grade10-h8-q2-two-extra-dual-independent-audit-v2.json", "6801fafdc5bc3423564a614421f2aa1bc92d202c3412b3d61f4f08a12d98bdf3")
dressed = get("actual-image-curvature-fourform-grade10-h8-dressed-raw-independent-audit-v1.json", "0ecc0fa8c641789e135163efe3153894cb853ed9ff978a77b2b8f93869281cc3")
ambient = get("actual-image-curvature-fourform-grade10-h8-five-row-independent-binder-v1.json", "fe2dc96a121bab921982eac8d722294de828013194aa52d1b71dda63de35e7a7")
manifest = get("actual-image-curvature-fourform-grade10-full38-source-manifest.json", "1c4f616d2a8adcfb00a8ddc73112375a59e91674ab303813498c60b3a83e07b2")
copies = get("actual-image-curvature-fourform-grade14-q2-theta18-00010-copies.json", sha(BASE / "actual-image-curvature-fourform-grade14-q2-theta18-00010-copies.json"))
old = get("actual-image-curvature-fourform-grade14-h6-six-source-target-rank.json", "b3262eaa089bab953597cfdc9230be9336aaff99529efe90df531a9bd5bec05f")

for p, digest in producer["input_sha256"].items():
    assert sha(ROOT / p) == digest, p
for p, digest in ambient["bindings"].items():
    assert sha(ROOT / p) == digest, p
for p, digest in dressed["input_sha256"].items():
    assert sha(ROOT / p) == digest, p
assert copies["geometric_equals_factor_times_copy2"] == -8
assert manifest["ordered_columns"][17]["payload_sha256"] == copies["entries"][1]["payload_sha256"]
idx = [1,2,3,16,17,18,30,35,37]
assert producer["nine_source_indices"] == idx
assert all(manifest["ordered_columns"][i]["first_height"] == 8 for i in idx)
assert [fock.charge(output) for _, output in producer["selected_rows"]] == [6,-6,-6,6,6]
assert "transpose-forward" in q2a["scope"] and "inverse-transpose" in q2a["scope"]
assert "transpose-forward" in q2b["scope"] and "inverse-transpose" in q2b["scope"]
assert old["operator_order"]
assert len(old["sources"]) == 6
for name, digest in old["input_sha256"].items():
    assert sha(ROOT / name) == digest

rows = producer["selected_rows"]
values = producer["nine_source_raw_target_matrix"]
assert rows == raw["selected_rows"] == ambient["selected_rows"]
assert values == raw["full_five_by_nine_raw_target_matrix"]
names = ["q2-theta14-00010-copy1", "q2-theta14-00010-copy2", "q2-theta14-10100"]
for i, entry in enumerate(q2a["rows"] + q2b["rows"]):
    assert [entry["input"], entry["output"]] == rows[i]
    assert values[i][:3] == [entry["source_values"][name] for name in names]

# Three dressed rows use an independent full-PBW six-source replay. The other
# two use the archived direct grade14 literal rows; all five are charge-six.
dressed_rows = dressed["dressed_five_by_six_matrix"]
assert values[0][3:] == dressed_rows[4]
assert values[3][3:] == dressed_rows[1]
assert values[4][3:] == dressed_rows[2]
for row in values:
    assert len(row) == 9
assert ambient["raw_columns_per_new_row"] == {"1":636,"3":24484,"5":186679,"7":477743}

branch_checks = {}
for sign in ("plus", "minus"):
    basis = [[Fraction(x) for x in row] for row in h6["branches"][sign]["corrected_full38_source_basis"]]
    assert len(basis) == rank(basis) == 22
    matrix = [[sum(Fraction(row[k]) * b[idx[k]] for k in range(9)) for b in basis] for row in values]
    assert rank(matrix) == 5
    assert rank(matrix[:3]) == 3
    saved = [[Fraction(x) for x in row] for row in producer["branches"][sign]["corrected_full38_source_basis"]]
    assert len(saved) == rank(saved) == 17
    assert rank(basis + saved) == 22
    for v in saved:
        assert all(sum(Fraction(row[k]) * v[idx[k]] for k in range(9)) == 0 for row in values)
    # The independent extra h6 row is separate. Its joint rank is needed for
    # any later sequential dimension statement.
    h6extra = [0] * 38
    for k, value in zip([4,5,6,7,22,23,32],
                        [324403200,-72483840,3690086400,-3811737600,-12080640,-158822400,12080640]):
        h6extra[k] = value
    extra = [sum(Fraction(x)*v for x,v in zip(h6extra,b)) for b in basis]
    joint_rank = rank(matrix + [extra])
    assert joint_rank in (5,6)
    branch_checks[sign] = {"h8_five_row_rank_on_corrected22":5,
                           "joint_with_additional_h6_row_rank":joint_rank,
                           "joint_residual_dimension":22-joint_rank}

result = {
    "schema":"p06-grade10-h8-corrected-post-h6-five-row-independent-v1",
    "passed":True,
    "scope":"Independent binding of two-rotor primitive q2, direct literal dressed six via archived grade14 formal-to-filtered-split-to-forward-unit path, exact five-row rank on corrected h6 basis and complete same-literal h7 ambient zeros. Prior one-rotor q3 h6 basis is not used. Separate extra h6 row0-to-578 is tested for joint rank, but its sequential promotion needs a separate same-row correction binder.",
    "selected_rows":rows,
    "nine_source_indices":idx,
    "nine_source_raw_target_matrix":values,
    "branch_checks":branch_checks,
    "source_path_checks":{"primitive_q2_two_transpose_stages":True,"dressed_grade14_split_forward_direct_pbw":True,
                          "geometric_to_copy2_factor":-8,"literal_output_charges":[6,-6,-6,6,6]},
    "ambient_raw_columns_each_row":{"N1":636,"N3":24484,"N5":186679,"N7":477743},
    "input_sha256": {str((BASE/n).relative_to(ROOT)):sha(BASE/n) for n in [
        "actual-image-curvature-fourform-grade10-h8-corrected-post-h6-five-row-binder-v1.json",
        "actual-image-curvature-fourform-grade10-h6-corrected-three-row-necessary-binder-v1.json",
        "actual-image-curvature-fourform-grade10-h8-five-row-raw-independent-audit-v2.json",
        "actual-image-curvature-fourform-grade10-h8-five-row-independent-binder-v1.json",
        "actual-image-curvature-fourform-grade10-h8-dressed-raw-independent-audit-v1.json",
    ]}
}
out = BASE / "actual-image-curvature-fourform-grade10-h8-corrected-post-h6-five-row-independent-v1.json"
out.write_text(json.dumps(result,sort_keys=True,separators=(",",":"))+"\n")
print(out,sha(out),branch_checks)
