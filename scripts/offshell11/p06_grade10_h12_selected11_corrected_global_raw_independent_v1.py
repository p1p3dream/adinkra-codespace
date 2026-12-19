#!/usr/bin/env python3
"""Bind corrected complete h12 global raw rank and image-factor arithmetic."""

from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path

from p06_grade10_selected11_height_quotient_independent_v1 import rank, nullspace


ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"docs/11d-offshell-work/P06"
INPUT0=BASE/"actual-image-curvature-fourform-grade10-h12-selected11-full21-input0-independent-v2.json"
INPUT0_PRIMARY=BASE/"actual-image-curvature-fourform-grade10-h12-selected11-full21-input0-raw-rank-v2.json"
HIDDEN=BASE/"actual-image-curvature-fourform-grade10-h12-selected11-hidden-line-input1-independent-v1.json"
HIDDEN_PRIMARY=BASE/"actual-image-curvature-fourform-grade10-h12-selected11-hidden-line-input1-probe-v1.json"
ROW1=BASE/"actual-image-curvature-fourform-grade10-h12-full21-row1-282-dual-v1.json"
BASIS=BASE/"actual-image-curvature-fourform-grade10-h14-two-row-necessary-binder-v1.json"
H14=BASE/"actual-image-curvature-fourform-grade10-h14-selected11-global-raw-rank-independent-v1.json"
H14_ROWS=[BASE/f"actual-image-curvature-fourform-grade10-h14-full17-row{s}-{t}-dual-v1.json"
          for s,t in ((0,296),(2452,5259))]
IMAGE=BASE/"actual-image-curvature-fourform-grade10-selected11-image-quotient-preflight-v1.json"
GLOBAL=BASE/"actual-image-curvature-fourform-grade10-h12-h14-selected11-corrected-global-raw-binder-v1.json"
FACTOR=BASE/"actual-image-curvature-fourform-grade10-h12-selected11-corrected-image-factor-v1.json"
OUT=BASE/"actual-image-curvature-fourform-grade10-h12-h14-selected11-corrected-global-raw-independent-v1.json"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def dot(row,col):
    return sum(a*b for a,b in zip(row,col))


def main():
    assert not OUT.exists()
    paths=[INPUT0,INPUT0_PRIMARY,HIDDEN,HIDDEN_PRIMARY,ROW1,BASIS,H14,
           *H14_ROWS,IMAGE,GLOBAL,FACTOR]
    data={p:json.loads(p.read_text()) for p in paths}
    assert all(x["passed"] for x in data.values())
    result={}
    for sign in ("plus","minus"):
        basis=[[Fraction(x) for x in col] for col in
               data[BASIS]["branches"][sign]["remaining_full38_source_basis"]]
        assert len(basis)==11 and rank(basis,38)==11
        input0=[[Fraction(x) for x in row] for row in
                data[INPUT0_PRIMARY]["branches"][sign]["complete_input0_h12_pivot_rows_on_selected11"]]
        assert rank(input0,11)==8
        assert data[INPUT0]["branches"][sign]["complete_input0_raw_rank"]==8
        row1_full=[Fraction(x) for x in data[ROW1]["full38_raw_target_row"]]
        assert len(row1_full)==38
        row1=[dot(row1_full,col) for col in basis]
        assert [str(x) for x in row1]==data[ROW1]["branches"][sign]["projected_row_on_selected11"]
        assert rank(input0+[row1],11)==9
        h14=[[dot([Fraction(x) for x in data[path]["full38_raw_target_row"]],col)
              for col in basis] for path in H14_ROWS]
        assert rank(input0+h14,11)==10
        assert rank(input0+[row1]+h14,11)==11
        line=[Fraction(x) for x in data[HIDDEN]["branches"][sign]["primitive_line"]]
        assert all(dot([Fraction(x) for x in data[path]["full38_raw_target_row"]],line)==0
                   for path in H14_ROWS)
        assert dot(row1_full,line)==data[HIDDEN]["branches"][sign]["outputs"]["1"]["row282"]
        assert dot(row1_full,line)!=0
        assert data[HIDDEN]["branches"][sign]["outputs"]["0"]["support"]==0
        witness=[[Fraction(x) for x in row] for row in
                 data[IMAGE]["branches"][sign]["image_witness_rows_on_selected11"]]
        assert rank(witness,11)==3
        h12_kernel=nullspace(input0+[row1],11)
        assert len(h12_kernel)==2
        image_rank=rank([[dot(row,col) for col in h12_kernel] for row in witness],2)
        assert image_rank==2
        assert data[H14]["branches"][sign]["global_raw_rank"]==2
        target=input0+[row1]
        factor=data[FACTOR]["branches"][sign]
        weights=factor["primitive_integer_target_weights"]
        fw=factor["primitive_integer_nonnull_fhat_witness_weights"]
        assert len(weights)==9 and len(fw)==3 and math.gcd(*weights,*fw)==1
        weighted=[sum(weights[i]*target[i][j] for i in range(9)) for j in range(11)]
        image_weighted=[sum(fw[i]*witness[i][j] for i in range(3)) for j in range(11)]
        assert any(weighted) and weighted==image_weighted
        assert [str(x) for x in weighted]==factor["selected11_source_row"]
        assert rank(target+witness,11)==11
        assert len(nullspace(list(zip(*(target+[[-x for x in row] for row in witness]))),12))==1
        old=data[GLOBAL]["branches"][sign]
        assert old["h12_global_all_input_all_charge_raw_rank"]==9
        assert old["joint_h12_h14_all_input_all_charge_raw_rank"]==11
        assert old["nonnull_fhat_rank_on_h12_global_raw_kernel"]==2
        result[sign]={"h12_input0_rank":8,"h12_global_all_input_raw_rank":9,
                      "h12_raw_kernel_dimension":2,"h14_global_raw_rank":2,
                      "joint_h12_h14_global_raw_rank":11,"joint_raw_kernel_dimension":0,
                      "fhat_rank_on_h12_raw_kernel":2,
                      "corrected_image_factor_intersection_dimension":1,
                      "corrected_image_factor_nonzero":True,
                      "hidden_input1_row282":str(dot(row1_full,line))}
    report={"schema":"p06-grade10-h12-h14-selected11-corrected-global-raw-independent-v1",
            "passed":True,"branches":result,
            "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in paths},
            "scope":"Independent exact binder of full21 h12 source-coordinate upper rank9, complete input0 lower rank8, physically replayed input1 hidden-line nonzero, and h14 global raw rank2. Joint all-input raw rank11 follows on selected11. Corrected raw image-factor is exact rowspace arithmetic only. Ambient correction quotient and selector remain open."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))


if __name__=="__main__":
    main()
