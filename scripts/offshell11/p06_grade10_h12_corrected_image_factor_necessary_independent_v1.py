#!/usr/bin/env python3
"""Independent binder for the corrected h12 image-factor necessary row."""

from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path

from p06_grade10_selected11_height_quotient_independent_v1 import rank, nullspace


ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"docs/11d-offshell-work/P06"
PRODUCER=BASE/"actual-image-curvature-fourform-grade10-h12-corrected-image-factor-necessary-binder-v1.json"
GLOBAL=BASE/"actual-image-curvature-fourform-grade10-h12-h14-selected11-corrected-global-raw-independent-v1.json"
FACTOR=BASE/"actual-image-curvature-fourform-grade10-h12-selected11-corrected-image-factor-v1.json"
INPUT0=BASE/"actual-image-curvature-fourform-grade10-h12-selected11-full21-input0-raw-rank-v2.json"
ROW1=BASE/"actual-image-curvature-fourform-grade10-h12-full21-row1-282-dual-v1.json"
IMAGE=BASE/"actual-image-curvature-fourform-grade10-selected11-image-quotient-preflight-v1.json"
SOURCE=BASE/"actual-image-curvature-fourform-grade10-h14-two-row-necessary-independent-v1.json"
CONTROLS=[BASE/"actual-image-curvature-fourform-grade10-h12-corrected-image-factor-controls-independent-v2.json",
          BASE/"actual-image-curvature-fourform-grade10-h12-corrected-image-factor-controls-high-independent-v1.json"]
COUNTS={1:636,3:24484,5:186679,7:477743,9:477743,11:186679}
SECTORS={1:[24,63,63,135,351],3:[1197,2447,2447,4791,13602],
         5:[9560,18681,18681,35808,103949],
         7:[24770,47835,47835,91077,266226],
         9:[24770,47835,47835,91077,266226],
         11:[9560,18681,18681,35808,103949]}
OUT=BASE/"actual-image-curvature-fourform-grade10-h12-corrected-image-factor-necessary-independent-v1.json"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def checked(path):
    receipt=json.loads(path.read_text())
    assert receipt["passed"]
    for relative,expected in receipt.get("input_sha256",{}).items():
        assert sha(ROOT/relative)==expected,(path,relative)
    return receipt


def dot(row,col):
    return sum(a*b for a,b in zip(row,col))


def main():
    assert not OUT.exists()
    paths=[PRODUCER,GLOBAL,FACTOR,INPUT0,ROW1,IMAGE,SOURCE,*CONTROLS]
    data={path:checked(path) for path in paths}
    control_lookup={(row["branch"],row["radical_degree"]):row
                    for path in CONTROLS for row in data[path]["controls"]}
    assert len(control_lookup)==12
    branches={}
    for sign in ("plus","minus"):
        a=[[Fraction(x) for x in row] for row in data[INPUT0]["branches"][sign][
            "complete_input0_h12_pivot_rows_on_selected11"]]
        b=[Fraction(x) for x in data[ROW1]["branches"][sign]["projected_row_on_selected11"]]
        witness=[[Fraction(x) for x in row] for row in data[IMAGE]["branches"][sign][
            "image_witness_rows_on_selected11"]]
        assert rank(a,11)==8 and rank(a+[b],11)==9 and rank(witness,11)==3
        weights=data[FACTOR]["branches"][sign]["primitive_integer_target_weights"]
        image_weights=data[FACTOR]["branches"][sign][
            "primitive_integer_nonnull_fhat_witness_weights"]
        assert len(weights)==9 and len(image_weights)==3
        assert math.gcd(*weights,*image_weights)==1
        selected=[sum(weights[i]*row[j] for i,row in enumerate(a+[b]))
                  for j in range(11)]
        fhat=[sum(image_weights[i]*row[j] for i,row in enumerate(witness))
              for j in range(11)]
        assert any(selected) and selected==fhat
        assert [str(x) for x in selected]==data[FACTOR]["branches"][sign][
            "selected11_source_row"]
        kernel=nullspace([selected],11)
        assert len(kernel)==10
        assert rank([[dot(row,vec) for vec in kernel] for row in witness],10)==2
        assert data[GLOBAL]["branches"][sign]["joint_h12_h14_global_raw_rank"]==11
        assert data[SOURCE]["branches"][sign]["selected_source_dimension_after"]==11
        sector_checks={}
        for n,count in COUNTS.items():
            producer=BASE/f"actual-image-curvature-fourform-grade10-h12-corrected-image-factor-n{n}-{sign}-preflight-v1.json"
            independent=BASE/f"actual-image-curvature-fourform-grade10-h12-corrected-image-factor-n{n}-{sign}-independent-v1.json"
            p,i=checked(producer),checked(independent)
            assert p["branch"]==i["branch"]==sign
            assert p["radical_degree"]==i["radical_degree"]==n
            assert p["primitive_weights"]==i["primitive_weights_reconstructed"]==weights
            assert p["literal_rows"]==[[0,x] for x in (296,386,872,920,962,1976,2018,32771)]+[[1,282]]
            assert p["full_pbw_reverse_by_input"]==i["full_pbw_reverse_by_input"]
            assert len(p["full_pbw_reverse_by_input"]["1"])==7
            assert [row["raw_target_weight_columns"] for row in p["entries"]]==SECTORS[n]
            assert [row["raw_target_weight_columns"] for row in i["entries"]]==SECTORS[n]
            assert p["all_sectors_zero"] and i["complete_raw_target_weight_basis_zero"]
            assert all(row["all_rows_zero"] for row in p["entries"]+i["entries"])
            assert i["complete_raw_target_weight_columns"]==count
            control=control_lookup[sign,n]
            assert control["exact_weighted_output"]==control["one_record_doubling_delta"]
            assert control["exact_weighted_output"]!=["0","0"]
            bound=data[PRODUCER]["branches"][sign]["complete_ambient_h11_sectors"][str(n)]
            assert bound["producer_sha256"]==sha(producer)
            assert bound["independent_sha256"]==sha(independent)
            paths.extend([producer,independent])
            sector_checks[str(n)]={"raw_columns":count,"independent_sha256":sha(independent),
                                   "unrestricted_positive_control":True}
        assert sum(COUNTS.values())==1353964
        claimed=data[PRODUCER]["branches"][sign]
        assert claimed["selected_source_dimension_before"]==11
        assert claimed["selected_source_dimension_after_necessary_row"]==10
        assert claimed["nonnull_fhat_image_rank_before"]==3
        assert claimed["nonnull_fhat_image_rank_after_necessary_row"]==2
        assert claimed["complete_ambient_raw_columns"]==1353964
        branches[sign]={"selected_source_dimension_before":11,
                        "selected_source_dimension_after_necessary_row":10,
                        "nonnull_fhat_rank_before":3,"nonnull_fhat_rank_after":2,
                        "complete_ambient_raw_columns":1353964,
                        "sector_checks":sector_checks,
                        "corrected_weighted_row_nonzero":True,
                        "full_input1_output282_reverse_support":7}
    report={"schema":"p06-grade10-h12-corrected-image-factor-necessary-independent-v1",
            "passed":True,"branches":branches,
            "input_sha256":{str(path.relative_to(ROOT)):sha(path) for path in paths},
            "scope":"Independent exact binder for the corrected complete-full21 h12 selected11 necessary image-factor row. The nine-literal-row functional lies nontrivially in normalized-nonnull Fhat rowspace, annihilates all raw type768 h11 ambient sectors N11+sN9+s²N7+s³N5+s⁴N3+s⁵N1 in both branches, and has nonzero unrestricted controls in every degree. Thus selected11 source dimension necessarily falls to10 and Fhat image rank3 to2. Other heights, correction quotients and full selector exclusion remain open."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))


if __name__=="__main__":
    main()
