#!/usr/bin/env python3
"""Exact source-only and correction-screened h4 quotient on corrected grade-ten planes."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_full38_post_h4_intersection import nullspace, rank

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
FILES = {
    "parent15": P06 / "actual-image-curvature-fourform-grade10-h6-row0-872-necessary-independent-v1.json",
    "later6": P06 / "actual-image-curvature-fourform-grade10-corrected-post-h6-872-later-chain-v1.json",
    "h4_raw": P06 / "actual-image-curvature-fourform-grade10-corrected9-h4-six-row-reprojection-preflight-v1.json",
    "h4_reuse": P06 / "actual-image-curvature-fourform-grade10-h4-six-literal-row-reuse-independent-v1.json",
    "h4_inventory": P06 / "actual-image-curvature-fourform-grade10-h4-eleven-source-inventory.json",
}
OUT = P06 / "actual-image-curvature-fourform-grade10-corrected15-h4-joint-quotient-preflight-v1.json"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def quotient(parent,rows):
    m = [[sum(Fraction(row[j])*v[j] for j in range(38)) for v in parent] for row in rows]
    ker = nullspace(m,len(parent))
    basis = [[sum(c[k]*parent[k][j] for k in range(len(parent))) for j in range(38)] for c in ker]
    return basis,rank(m,len(parent))


def main():
    assert not OUT.exists()
    data={k:json.loads(p.read_text()) for k,p in FILES.items()}
    assert all(v["passed"] for v in data.values())
    h4rows = data["h4_raw"]["full38_raw_source_rows"]
    h4idx = data["h4_raw"]["source_indices"]
    assert len(h4rows)==6 and len(h4idx)==11
    assert h4idx == [10,11,12,13,14,15,26,27,28,29,34]
    assert len(data["h4_inventory"]["entries"])==11
    out={"schema":"p06-grade10-corrected15-h4-joint-quotient-preflight-v1",
         "passed":True,"literal_h4_rows":data["h4_raw"]["literal_rows"],
         "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in FILES.values()},
         "branches":{},
         "scope":"Exact rank preflight using independently audited basis-independent h4 literal source/ambient rows and certified corrected15 parent. h4 raw reconstruction and later six-row 15→9 chain remain under new-plane independent audit; no selector promotion before those seal."}
    for sign in ("plus","minus"):
        parent=[[Fraction(x) for x in row] for row in data["parent15"]["branches"][sign]["independent_kernel_basis"]]
        later=[[Fraction(x) for x in row] for row in data["later6"]["branches"][sign]["full38_source_basis"]]
        assert len(parent)==15 and len(later)==9
        h4child, h4rank=quotient(parent,h4rows)
        jointchild,joint_rank=quotient(later,h4rows)
        assert h4rank==6 and len(h4child)==9
        assert joint_rank==6 and len(jointchild)==3
        h4coord = [[v[j] for v in later] for j in h4idx]
        assert rank(h4coord,9)==6
        assert all(v[j]==0 for v in jointchild for j in h4idx)
        out["branches"][sign]={
            "certified_parent_dimension":15,"h4_rank_on_parent":h4rank,
            "post_h4_dimension":9,"later_six_row_dimension":9,
            "h4_rank_on_later9":joint_rank,"conditional_joint_dimension":3,
            "complete_h4_source_coordinate_rank_on_later9":6,
            "post_h4_source_basis":[[str(x) for x in row] for row in h4child],
            "conditional_joint_full38_source_basis":[[str(x) for x in row] for row in jointchild]}
        print(sign,"15->9 and 9->3; h4 jet zero on final3",flush=True)
    OUT.write_text(json.dumps(out,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))


if __name__=="__main__":main()
