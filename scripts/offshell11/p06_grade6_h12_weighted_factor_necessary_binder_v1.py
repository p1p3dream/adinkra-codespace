#!/usr/bin/env python3
"""Join the correction-clean h12 factor row to each grade-six branch."""

import json

from p06_grade6_full56_allcharge_remote_rank_v1 import modular_add
from p06_grade6_h4_first_jets_v1 import ROOT, P06, sha

RANK=P06/"actual-image-curvature-fourform-grade6-full56-allcharge-remote-rank-v1.json"
H2=P06/"actual-image-curvature-fourform-grade6-h2-four-row-necessary-binder-v1.json"
H4=P06/"actual-image-curvature-fourform-grade6-h4-six-row-necessary-binder-v1.json"
H6=P06/"actual-image-curvature-fourform-grade6-h6-three-reuse-forward-v1.json"
H8=P06/"actual-image-curvature-fourform-grade6-h8-five-reuse-forward-preflight-v1.json"
H10=P06/"actual-image-curvature-fourform-grade6-h10-three-reuse-forward-preflight-v1.json"
H10_BINDER=P06/"actual-image-curvature-fourform-grade6-h10-three-row-necessary-binder-v1.json"
H12_FORWARD=P06/"actual-image-curvature-fourform-grade6-h12-weighted-factor-forward-preflight-v1.json"
H12_DUAL=P06/"actual-image-curvature-fourform-grade6-h12-weighted-factor-dual-independent-v1.json"
H12_LITERAL=P06/"actual-image-curvature-fourform-grade6-h12-row0-2-forward-preflight-v1.json"
OUT=P06/"actual-image-curvature-fourform-grade6-h12-weighted-factor-necessary-binder-v1.json"
I2=(25,26,27,43)
I4=(14,15,16,17,18,37,38,39,49)
I6=(5,6,7,8,9,10,28,29,30,31,32,33,44,45,46,47,52)
I8=(2,3,19,20,21,22,40,41,50)
I10=(1,11,12,13,34,35,36,48,53,55)
I12=(0,4,23,24,42,51,54)
PRIMES=(1000003,1000033,1000037)


def rank(rows,prime):
    basis={}
    for row in rows:
        modular_add(row,basis,prime)
    return len(basis)


def expand(indices,values):
    row=[0]*56
    for index,value in zip(indices,values):
        row[index]=value
    return row


def source_rows(receipt,indices):
    assert [item["index"] for item in receipt["records"]]==list(indices)
    return [expand(indices,[item["row_numerators"][f"{inp}:{out}"]
                            for item in receipt["records"]])
            for inp,out in receipt["literal_rows"]]


def main():
    assert not OUT.exists()
    paths=(RANK,H2,H4,H6,H8,H10,H10_BINDER,H12_FORWARD,H12_DUAL,H12_LITERAL)
    raw,h2,h4,h6,h8,h10,h10_binder,h12,h12_dual,literal=[
        json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in
               (raw,h2,h4,h6,h8,h10,h10_binder,h12,h12_dual,literal))
    assert h12_dual["all_50_source_cells_forward_dual_equal"]
    assert tuple(h12["h4_third_jet_indices"])==I4
    assert tuple(h12["h8_second_jet_indices"])==I8
    assert tuple(h12["h12_first_jet_indices"])==I12
    assert [item["index"] for item in literal["records"]]==list(I4+I8+I12)
    assert all(item["row_numerator"]==0 for item in literal["records"])
    rows2=[expand(I2,item["source_numerators"]) for item in h2["selected_rows"]]
    rows4=[expand(I4,item["nine_source_numerators"]) for item in h4["six_selected_rows"]]
    rows6=source_rows(h6,I6)
    rows8=source_rows(h8,I4+I8)
    rows10=source_rows(h10,I6+I10)
    branches={}
    for sign in ("plus","minus"):
        weighted=expand(I4+I8+I12,[int(item["weighted_source_numerators"][sign])
                                    for item in h12["records"]])
        assert all(weighted[index]==0 for index in I12)
        h4_h8_h12={str(prime):rank(rows4+rows8+[weighted],prime) for prime in PRIMES}
        assert all(value==10 for value in h4_h8_h12.values())
        c_rows=[item["row"] for item in raw["branches"][sign]["C_witnesses"]]
        c_restricted={str(prime):rank([[row[index] for index in I12]
                                      for row in c_rows],prime) for prime in PRIMES}
        assert all(value==3 for value in c_restricted.values())
        joint={str(prime):rank(c_rows+rows2+rows4+rows6+rows8+rows10+[weighted],prime)
               for prime in PRIMES}
        assert all(value==23 for value in joint.values())
        branches[sign]={"selected_necessary_rank":23,
                        "selected_necessary_dimension":33,
                        "three_prime_joint_ranks":joint,
                        "h4_h8_plus_weighted_rank":h4_h8_h12,
                        "C_rank_three_on_first_h12_seven_columns":c_restricted,
                        "weighted_row_zero_on_first_h12_seven_columns":True}
    report={"schema":"p06-grade6-h12-weighted-factor-necessary-binder-v1","passed":True,
            "source_channels":56,"literal_h12_row0_to2_all_25_source_cells_zero":True,
            "weighted_factor_literal_rows":h12["literal_rows"],
            "complete_ambient_h11_correction":h12["complete_ambient_h11_correction"],
            "complete_raw_target_weight_columns_zero_per_branch":1353964,
            "branches":branches,
            "input_sha256":{str(path.relative_to(ROOT)):sha(path) for path in paths},
            "scope":"Each sign branch has one archived nine-literal-row h12 target covector independently certified zero on the complete N1/N3/N5/N7/N9/N11 ambient correction. Direct-forward and independent dual grade-six source values agree on all 25 channels per branch. The covector adds one selected necessary relation after h10, leaving 33/56. The literal row 0-to-2 adds none. This is not a complete h12 selector or parent exclusion."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),branches,flush=True)


if __name__=="__main__":
    main()
