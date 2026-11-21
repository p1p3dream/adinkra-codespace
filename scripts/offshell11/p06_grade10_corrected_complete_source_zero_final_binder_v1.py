#!/usr/bin/env python3
"""Bind the complete corrected grade-ten selected necessary source-zero chain."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_full38_post_h4_intersection import rank

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
NAMES={
 "source":"actual-image-curvature-fourform-grade10-full38-manifest-independent-audit-v1.json",
 "c_rank":"actual-image-curvature-fourform-grade10-full38-stream-independent-audit-v2.json",
 "post_h4":"actual-image-curvature-fourform-grade10-post-h4-c-intersection-independent-audit-v1.json",
 "corrected_h6":"actual-image-curvature-fourform-grade10-h6-corrected-binder-independent-v1.json",
 "extra_h6_578":"actual-image-curvature-fourform-grade10-h6-row0-578-necessary-independent-v1.json",
 "h6_h8":"actual-image-curvature-fourform-grade10-h6-h8-corrected-joint-six-row-independent-v1.json",
 "extra_h6_872":"actual-image-curvature-fourform-grade10-h6-row0-872-necessary-independent-v1.json",
 "later_six":"actual-image-curvature-fourform-grade10-corrected15-later-chain-independent-v1.json",
 "h4_joint":"actual-image-curvature-fourform-grade10-corrected15-h4-joint-independent-v1.json",
 "nested_chain":"actual-image-curvature-fourform-grade10-corrected-source-chain-nested-independent-v1.json",
 "h4_basis":"actual-image-curvature-fourform-grade10-corrected15-h4-joint-quotient-preflight-v1.json",
 "h8_raw":"actual-image-curvature-fourform-grade10-corrected3-h8-three-row-raw-binder-v1.json",
 "h8_raw_ind":"actual-image-curvature-fourform-grade10-corrected3-h8-raw-three-row-independent-v1.json",
 "n1":"actual-image-curvature-fourform-grade10-corrected3-h8-three-rows-n1-ambient-independent-v1.json",
 "n3":"actual-image-curvature-fourform-grade10-corrected3-h8-three-rows-n3-ambient-independent-v1.json",
 "n5":"actual-image-curvature-fourform-grade10-corrected3-h8-three-rows-n5-ambient-independent-v1.json",
 "n7":"actual-image-curvature-fourform-grade10-corrected3-h8-three-rows-n7-ambient-independent-v1.json",
 "n7_producer":"actual-image-curvature-fourform-grade10-corrected3-h8-n7-three-row-indexed-v1.json",
 "n7_link":"actual-image-curvature-fourform-grade10-corrected3-h8-n7-producer-binding-independent-v1.json",
 "low_controls":"actual-image-curvature-fourform-grade10-corrected3-h8-w1w3-controls-independent-v1.json",
 "high_controls":"actual-image-curvature-fourform-grade10-corrected3-h8-w5w7-controls-independent-v1.json",
}
OUT=P06/"actual-image-curvature-fourform-grade10-corrected-complete-source-zero-final-binder-v1.json"

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def det3(a):
    return a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])-a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])+a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0])

def main():
    assert not OUT.exists()
    paths={k:P06/v for k,v in NAMES.items()}
    data={k:json.loads(p.read_text()) for k,p in paths.items()}
    assert all(x["passed"] for x in data.values())
    assert data["source"]["complete_source_dimension"]==38
    assert data["h8_raw_ind"]["input_sha256"][str(paths["h8_raw"].relative_to(ROOT))]==sha(paths["h8_raw"])
    assert data["n7_link"]["input_sha256"][str(paths["n7_producer"].relative_to(ROOT))]==sha(paths["n7_producer"])
    assert data["n7_link"]["input_sha256"][str(paths["n7"].relative_to(ROOT))]==sha(paths["n7"])
    assert data["n7_producer"]["full_raw_target_weight_basis_zero"]
    assert [x["target_weight_columns_scanned_until_first_hit"] for x in data["n7_producer"]["entries"]]==[24770,47835,47835,91077,266226]
    rows=[[0,296],[1,3],[1,282]]
    assert data["h8_raw"]["literal_rows"]==rows
    assert data["h8_raw_ind"]["literal_rows"]==rows
    assert all(data[f"n{n}"]["literal_rows"]==rows for n in (1,3,5,7))
    assert all(data[f"n{n}"]["complete_raw_target_weight_columns"]==m
               and data[f"n{n}"]["three_row_response_rank"]==0
               for n,m in ((1,636),(3,24484),(5,186679),(7,477743)))
    assert len(data["low_controls"]["controls"])==len(data["high_controls"]["controls"])==6
    assert data["h8_raw_ind"]["live_indices"]==[1,2,3,16,17,18,30,35,37]
    assert len(data["h8_raw_ind"]["h8_candidates"])==21
    assert len(data["h8_raw_ind"]["omitted_zero_indices"])==12
    branches={}
    for sign in ("plus","minus"):
        assert data["c_rank"]["branches"][sign]["C_exact_rank"]==3
        assert data["c_rank"]["branches"][sign]["C_kernel_dimension"]==35
        assert data["post_h4"]["branches"][sign]["post_h4_constrained_dimension"]==25
        assert data["corrected_h6"]["branches"][sign]["corrected_kernel_rank"]==22
        assert data["extra_h6_578"]["branches"][sign]["necessary_dimension_after_row"]==21
        assert data["h6_h8"]["branch_checks"][sign]["remaining_source_dimension"]==16
        assert data["extra_h6_872"]["branches"][sign]["necessary_dimension"]==15
        assert data["later_six"]["branches"][sign]["necessary_dimension"]==9
        assert data["h4_joint"]["branches"][sign]["joint_necessary_dimension"]==3
        assert data["nested_chain"]["branches"][sign]["nested_exact_dimensions"]==[38,35,25,22,21,16,15,9,3]
        assert data["h8_raw_ind"]["branches"][sign]["rank"]==3
        assert data["h8_raw_ind"]["branches"][sign]["omitted_twelve_exact_zero"]
        basis=[[Fraction(x) for x in row] for row in data["h4_basis"]["branches"][sign]["conditional_joint_full38_source_basis"]]
        assert len(basis)==3 and rank(basis,38)==3
        indices=data["h8_raw"]["h8_source_indices"]
        matrix=[[sum(Fraction(row[k])*v[indices[k]] for k in range(9)) for v in basis]
                for row in data["h8_raw"]["full_nine_source_target_rows"]]
        determinant=det3(matrix)
        assert determinant and rank(matrix,3)==3
        assert str(determinant)==data["h8_raw"]["branches"][sign]["determinant"]
        branches[sign]={"necessary_dimension_chain":[38,35,25,22,21,16,15,9,3,0],
                        "h8_exact_determinant":str(determinant),"selected_source_kernel_dimension":0}
    result={"schema":"p06-grade10-corrected-complete-source-zero-final-binder-v1","passed":True,
            "category":"homogeneous grade10 strict regular-G4 common physical-84 parameter A-prime; normalized nonnull p=z test",
            "branches":branches,"h8_literal_rows":rows,
            "h8_complete_ambient_raw_columns_per_row":636+24484+186679+477743,
            "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in paths.values()},
            "scope":"Every homogeneous 38-channel strict regular-G4 common-parameter grade10 source satisfying the listed necessary null-selector rows is zero in both normalized nonnull branches. This excludes nonzero sources in this declared homogeneous class only; mixed grades, other parent categories, full off-shell closure and universal irreducibility are not addressed."}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))

if __name__=="__main__":main()
