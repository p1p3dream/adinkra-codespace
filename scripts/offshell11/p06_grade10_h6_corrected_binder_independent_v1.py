#!/usr/bin/env python3
"""Independent exact source-kernel audit of the corrected grade-ten h6 gate."""
from __future__ import annotations

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
PRODUCER = P06 / "actual-image-curvature-fourform-grade10-h6-corrected-three-row-necessary-binder-v1.json"
POST = P06 / "actual-image-curvature-fourform-grade10-full38-post-h4-intersection-v1.json"
RAW = P06 / "actual-image-curvature-fourform-grade10-h6-three-row-two-rotor-independent-v2.json"
OUT = P06 / "actual-image-curvature-fourform-grade10-h6-corrected-binder-independent-v1.json"


def sha(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def rank(rows: list[list[Fraction]]) -> int:
    pivots = {}
    for source in rows:
        v = source[:]
        for p in sorted(pivots):
            if v[p]:
                a=v[p]
                v=[x-a*y for x,y in zip(v,pivots[p])]
        p=next((j for j,x in enumerate(v) if x),None)
        if p is not None:
            a=v[p]
            pivots[p]=[x/a for x in v]
    return len(pivots)


def main() -> None:
    assert not OUT.exists()
    producer,post,raw=[json.loads(p.read_text()) for p in (PRODUCER,POST,RAW)]
    assert all(x["passed"] for x in (producer,post,raw))
    for name,digest in producer["input_sha256"].items():
        assert sha(ROOT/name)==digest,name
    assert producer["source_indices"]==raw["h6_source_indices"]==[4,5,6,7,22,23,32]
    assert producer["literal_rows"]==raw["selected_rows"]
    assert producer["ambient_h5_complete_raw_columns_per_row"]==186679+24484+636
    matrix=[[Fraction(x) for x in row] for row in raw["corrected_three_by_seven_raw_matrix"]]
    indices=producer["source_indices"]
    branches={}
    for sign in ("plus","minus"):
        parent=[[Fraction(x) for x in row] for row in post["branches"][sign]["post_h4_basis"]]
        basis=[[Fraction(x) for x in row] for row in producer["branches"][sign]["corrected_full38_source_basis"]]
        assert len(parent)==25 and all(len(x)==38 for x in parent) and rank(parent)==25
        assert len(basis)==22 and all(len(x)==38 for x in basis) and rank(basis)==22
        assert rank(parent+basis)==25
        projected=[[sum(row[k]*v[indices[k]] for k in range(7)) for v in parent] for row in matrix]
        assert rank(projected)==producer["branches"][sign]["corrected_three_row_rank"]==3
        assert all(sum(row[k]*v[indices[k]] for k in range(7))==0
                   for row in matrix for v in basis)
        branches[sign]={"parent_rank":25,"corrected_raw_rank":3,
                        "corrected_kernel_rank":22,"output_basis_in_parent_span":True,
                        "all_66_source_row_dots_zero":True}
    result={"schema":"p06-grade10-h6-corrected-binder-independent-v1","passed":True,
            "producer_sha256":sha(PRODUCER),"bound_input_sha256":producer["input_sha256"],
            "branches":branches,
            "scope":"Independent exact arithmetic/hash audit of corrected three-row 25-to-22 necessary gate, including bound full N1/N3/N5 correction replays. Old later source bases remain invalid and require a rebuilt chain. No full grade-ten verdict."}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print(OUT.relative_to(ROOT),sha(OUT))


if __name__=="__main__":main()
