#!/usr/bin/env python3
"""Independent rational grade12 h7 two-row necessary reduction."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade12_h5_necessary_independent_audit import nullspace, rref

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
PRIMARY=P06/"actual-image-curvature-fourform-grade12-h7-two-row-necessary-reduction.json"
FULL=P06/"actual-image-curvature-fourform-grade12-full29-stream-rank.json"
H3=P06/"actual-image-curvature-fourform-grade12-h3-hook-target-independent-audit.json"
H5=P06/"actual-image-curvature-fourform-grade12-h5-target-independent-audit.json"
H7=P06/"actual-image-curvature-fourform-grade12-h7-target-independent-audit.json"
GEOMETRY=P06/"actual-image-curvature-fourform-grade12-h7-geometric-scale-independent-audit.json"
N6=P06/"actual-image-curvature-fourform-grade16-h7-n6-full-independent-audit.json"
CORRECTION=P06/"actual-image-curvature-fourform-grade16-h7-complete-independent-audit.json"
OUT=P06/"actual-image-curvature-fourform-grade12-h7-necessary-independent-audit.json"


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def image_matrix(rows,names,source):
    return [[sum(item["source_values"][name]*vector[names.index(name)]
                 for name in item["source_values"]) for vector in source]
            for item in rows]


def lift_vectors(vectors,coefficients):
    return [[sum(coefficients[j][k]*vectors[k][i] for k in range(len(vectors)))
             for i in range(len(vectors[0]))] for j in range(len(coefficients))]


def main():
    paths=(PRIMARY,FULL,H3,H5,H7,GEOMETRY,N6,CORRECTION)
    primary,full,h3,h5,h7,geometry,n6,correction=[json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in (primary,full,h3,h5,h7,geometry,n6,correction))
    assert [(item["q"],item["physical_to_GPU_scale"]) for item in geometry["entries"]] == \
           [(2,-128),(4,-32),(6,-8),(8,-2)]
    assert len(h7["rows"])==4 and len(primary["selected_rows"])==2
    assert [item["input_output"] for item in h7["rows"][:2]]==primary["selected_rows"]
    assert n6["complete_raw_weight_columns_zero_per_row"]==335372
    assert [item["unit_input_output"] for item in n6["rows"]]==primary["selected_rows"]
    assert correction["complete_ambient_N6_raw_weight_row_zero_both"]
    names=full["ordered_columns"]
    results={}
    for branch in ("plus","minus"):
        kernel=full["branches"][branch]["C_integer_kernel_basis"]
        assert len(kernel)==26
        after_h1=[vector for vector in kernel if vector[-3:]==[0,0,0]]
        assert len(after_h1)==23
        h3_coeff=nullspace(image_matrix(h3["rows"],names,after_h1))
        assert len(h3_coeff)==19
        after_h3=lift_vectors(after_h1,h3_coeff)
        h5_coeff=nullspace(image_matrix(h5["rows"],names,after_h3))
        assert len(h5_coeff)==16
        after_h5=lift_vectors(after_h3,h5_coeff)
        projected=image_matrix(h7["rows"][:2],names,after_h5)
        _,pivots=rref(projected)
        assert len(pivots)==2
        minor=projected[0][pivots[0]]*projected[1][pivots[1]]-\
              projected[0][pivots[1]]*projected[1][pivots[0]]
        assert minor!=0
        assert pivots==[0,1]
        assert minor==primary["branches"][branch]["minor_determinant"]
        assert minor==-26072311717586534400
        results[branch]={"post_h5_dimension":16,"h7_row_rank":2,
                         "necessary_dimension_after_h7":14,
                         "minor_basis_indices":pivots,"minor":str(minor)}
    report={"schema":"p06-grade12-h7-necessary-independent-audit-v1","passed":True,
            "branches":results,
            "ambient_h6_correction":"Complete N6 plus sN4+s²N2+s³N0 zero on the two literal Fhat rows, transferred from independently audited grade16 universal correction module.",
            "input_sha256":{str(path.relative_to(ROOT)):sha(path) for path in paths},
            "scope":"Independent grade12 h7 selected-row necessary 16-to-14 reduction after h1/h3/h5. All 12 target channels and off-row controls separately replayed, geometric GPU scaling all-mask, and complete h6 correction reused at identical literal rows. Higher heights and full selector remain open."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),results)


if __name__=="__main__":main()
