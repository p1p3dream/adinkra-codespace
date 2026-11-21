#!/usr/bin/env python3
"""Bind the corrected necessary source chain after the audited h6 row 0→872."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_full38_post_h4_intersection import nullspace, rank

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
NAMES = [
    "actual-image-curvature-fourform-grade10-h6-row0-872-necessary-independent-v1.json",
    "actual-image-curvature-fourform-grade10-h10-corrected-post-h8-two-row-binder-v3.json",
    "actual-image-curvature-fourform-grade10-h10-corrected-post-h8-independent-v3.json",
    "actual-image-curvature-fourform-grade10-corrected-later-four-row-chain-v1.json",
    "actual-image-curvature-fourform-grade10-corrected-later-four-row-chain-independent-v1.json",
]
OUT = P06 / "actual-image-curvature-fourform-grade10-corrected-post-h6-872-later-chain-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def reduce_basis(parent, rows):
    pulled = [[sum(Fraction(row[j])*Fraction(v[j]) for j in range(38)) for v in parent]
              for row in rows]
    ker = nullspace(pulled,len(parent))
    result = [[sum(Fraction(v[k])*Fraction(parent[k][j]) for k in range(len(parent)))
               for j in range(38)] for v in ker]
    return result,rank(pulled,len(parent))


def main():
    assert not OUT.exists()
    paths = [P06/name for name in NAMES]
    extra,h10,h10_ind,later,later_ind = [json.loads(path.read_text()) for path in paths]
    assert all(x["passed"] for x in (extra,h10,h10_ind,later,later_ind))
    assert h10_ind["producer_sha256"] == sha(paths[1])
    assert later_ind["input_sha256"][str(paths[3].relative_to(ROOT))] == sha(paths[3])
    h10rows = h10["full38_target_rows"]
    laterrows = [x["full38_raw_source_row"] for x in later["selected_rows"]]
    assert len(h10rows)==2 and len(laterrows)==4 and all(len(r)==38 for r in h10rows+laterrows)
    out = {"schema":"p06-grade10-corrected-post-h6-872-later-chain-v1",
           "passed":True,"selected_rows":h10["selected_rows"]+[x["literal_row"] for x in later["selected_rows"]],
           "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in paths},"branches":{},
           "scope":"Six independently source-complete and same-row correction-clean h10/h12/h14 rows reprojected onto certified h6 row0→872 15D basis. Necessary 15→9 only, not complete selector or family verdict."}
    for sign in ("plus","minus"):
        parent = [[Fraction(x) for x in row] for row in extra["branches"][sign]["independent_kernel_basis"]]
        assert len(parent)==15 and rank(parent,38)==15
        joint = h10rows+laterrows
        child,r = reduce_basis(parent,joint)
        assert r==6 and len(child)==9 and rank(child,38)==9
        assert all(sum(Fraction(row[j])*v[j] for j in range(38))==0 for row in joint for v in child)
        out["branches"][sign] = {"prior_dimension":15,"six_row_rank":r,"necessary_dimension":9,
                                "rank_prefix":[rank([[sum(Fraction(row[j])*v[j] for j in range(38)) for v in parent]
                                                     for row in joint[:i]],15) for i in range(1,7)],
                                "full38_source_basis":[[str(x) for x in row] for row in child]}
        print(sign,out["branches"][sign]["rank_prefix"],flush=True)
    OUT.write_text(json.dumps(out,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))


if __name__=="__main__":
    main()
