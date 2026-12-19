#!/usr/bin/env python3
"""Audit the two complementary raw Fhat factors and bounded h14 screens."""

from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path

from p06_grade10_selected11_height_quotient_independent_v1 import rank


ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"docs/11d-offshell-work/P06"
PRIMARY=BASE/"actual-image-curvature-fourform-grade10-selected11-remaining-image-factors-v1.json"
INPUT0=BASE/"actual-image-curvature-fourform-grade10-h12-selected11-full21-input0-raw-rank-v2.json"
ROW1=BASE/"actual-image-curvature-fourform-grade10-h12-full21-row1-282-dual-v1.json"
BASIS=BASE/"actual-image-curvature-fourform-grade10-h14-two-row-necessary-binder-v1.json"
H14_ROWS=[BASE/f"actual-image-curvature-fourform-grade10-h14-full17-row{s}-{t}-dual-v1.json"
          for s,t in ((0,296),(2452,5259))]
IMAGE=BASE/"actual-image-curvature-fourform-grade10-selected11-image-quotient-preflight-v1.json"
FIRST=BASE/"actual-image-curvature-fourform-grade10-h12-selected11-corrected-image-factor-v1.json"
SCANS=[BASE/f"actual-image-curvature-fourform-grade10-h14-remaining-two-image-factors-n{n}-{sign}-{kind}-v1.json"
       for n in (1,3) for sign in ("plus","minus") for kind in ("rank","independent")]
OUT=BASE/"actual-image-curvature-fourform-grade10-selected11-remaining-image-factors-independent-v1.json"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def dot(row,col):
    return sum(a*b for a,b in zip(row,col))


def main():
    assert not OUT.exists()
    paths=[PRIMARY,INPUT0,ROW1,BASIS,*H14_ROWS,IMAGE,FIRST,*SCANS]
    data={p:json.loads(p.read_text()) for p in paths}
    assert all(x["passed"] for x in data.values())
    for path in paths:
        for relative,expected in data[path].get("input_sha256",{}).items():
            assert sha(ROOT/relative)==expected
    branches={}
    for sign in ("plus","minus"):
        source_basis=[[Fraction(x) for x in col] for col in
                      data[BASIS]["branches"][sign]["remaining_full38_source_basis"]]
        h12=[[Fraction(x) for x in row] for row in
             data[INPUT0]["branches"][sign]["complete_input0_h12_pivot_rows_on_selected11"]]
        h12.append([Fraction(x) for x in data[ROW1]["branches"][sign]["projected_row_on_selected11"]])
        h14=[[dot([Fraction(x) for x in data[path]["full38_raw_target_row"]],col)
              for col in source_basis] for path in H14_ROWS]
        target=h12+h14
        witness=[[Fraction(x) for x in row] for row in
                 data[IMAGE]["branches"][sign]["image_witness_rows_on_selected11"]]
        assert rank(target,11)==11 and rank(witness,11)==3
        first_weights=data[FIRST]["branches"][sign]["primitive_integer_target_weights"]
        first_row=[sum(first_weights[i]*h12[i][j] for i in range(9)) for j in range(11)]
        assert any(first_row)
        second_rows=[]
        for index,item in enumerate(data[PRIMARY]["branches"][sign]["remaining_image_factors"]):
            weights=item["primitive_integer_target_weights"]
            assert len(weights)==11 and weights==item["h12_weights"]+item["h14_weights"]
            assert math.gcd(*weights)==1
            row=[sum(weights[i]*target[i][j] for i in range(11)) for j in range(11)]
            scale=Fraction(item["nonnull_witness_scale"])
            assert any(row) and row==[scale*x for x in witness[item["nonnull_fhat_witness_index"]]]
            second_rows.append(row)
        assert rank([first_row,*second_rows],11)==3
        checks={}
        for n,expected in ((1,636),(3,24484)):
            producer=BASE/f"actual-image-curvature-fourform-grade10-h14-remaining-two-image-factors-n{n}-{sign}-rank-v1.json"
            independent=BASE/f"actual-image-curvature-fourform-grade10-h14-remaining-two-image-factors-n{n}-{sign}-independent-v1.json"
            p,i=data[producer],data[independent]
            assert p["branch"]==i["branch"]==sign
            assert p["radical_degree"]==i["radical_degree"]==n
            assert p["primitive_weights_for_two_remaining_factors"]==i["primitive_weights_reconstructed"]
            assert p["full_pbw_reverse_by_input"]==i["full_pbw_reverse_by_input"]
            assert len(i["full_pbw_reverse_by_input"]["2452"])==29
            assert i["complete_raw_target_weight_columns"]==expected
            assert i["complete_raw_target_weight_basis_zero"] and i["two_factor_response_rank"]==0
            assert all(x["all_rows_zero"] for x in p["entries"]+i["entries"])
            checks[str(n)]={"raw_columns":expected,"independent_sha256":sha(independent)}
        branches[sign]={"joint_three_raw_fhat_factor_rank":3,
                        "two_remaining_factors_independent":True,
                        "h14_ambient_n1_n3_two_factor_rank_zero":checks,
                        "output5259_full_pbw_reverse_support":29}
    report={"schema":"p06-grade10-selected11-remaining-image-factors-independent-v1",
            "passed":True,"branches":branches,
            "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in paths},
            "scope":"Independent Fraction audit of two complementary raw Fhat image factors in the corrected eleven-row h12+h14 basis. They complete the first h12 factor to rank3. Separate complete raw type768 ambient N1/N3 screens show rank0 on both h14 factor components in both branches, including full 29-state PBW reverse for output5259. N5 and higher h13 corrections, selector quotient and image exclusion remain open."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))


if __name__=="__main__":
    main()
