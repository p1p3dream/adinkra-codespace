#!/usr/bin/env python3
"""Join two independently checked h14 rows to grade-six selected gates."""

import json

from p06_grade6_full56_allcharge_remote_rank_v1 import modular_add
from p06_grade6_h4_first_jets_v1 import ROOT, P06, sha

RANK=P06/"actual-image-curvature-fourform-grade6-full56-allcharge-remote-rank-v1.json"
H2=P06/"actual-image-curvature-fourform-grade6-h2-four-row-necessary-binder-v1.json"
H4=P06/"actual-image-curvature-fourform-grade6-h4-six-row-necessary-binder-v1.json"
H6=P06/"actual-image-curvature-fourform-grade6-h6-three-reuse-forward-v1.json"
H8=P06/"actual-image-curvature-fourform-grade6-h8-five-reuse-forward-preflight-v1.json"
H10=P06/"actual-image-curvature-fourform-grade6-h10-three-reuse-forward-preflight-v1.json"
H12=P06/"actual-image-curvature-fourform-grade6-h12-weighted-factor-forward-preflight-v1.json"
H12_BINDER=P06/"actual-image-curvature-fourform-grade6-h12-weighted-factor-necessary-binder-v1.json"
H14_FORWARD=P06/"actual-image-curvature-fourform-grade6-h14-two-reuse-forward-preflight-v1.json"
H14_DUAL=P06/"actual-image-curvature-fourform-grade6-h14-two-reuse-dual-independent-v1.json"
OUT=P06/"actual-image-curvature-fourform-grade6-h14-two-row-necessary-binder-v1.json"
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
    paths=(RANK,H2,H4,H6,H8,H10,H12,H12_BINDER,H14_FORWARD,H14_DUAL)
    raw,h2,h4,h6,h8,h10,h12,h12_binder,h14,h14_dual=[
        json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in
               (raw,h2,h4,h6,h8,h10,h12,h12_binder,h14,h14_dual))
    assert h14_dual["all_54_source_cells_forward_dual_equal"]
    assert tuple(h14["h6_third_jet_indices"])==I6
    assert tuple(h14["h10_second_jet_indices"])==I10
    assert h14["literal_rows"]==h14_dual["literal_rows"]
    assert h14["new_raw_target_weight_columns_zero_per_row"]=={
        "N11":186679,"N13":24484}
    rows2=[expand(I2,item["source_numerators"]) for item in h2["selected_rows"]]
    rows4=[expand(I4,item["nine_source_numerators"]) for item in h4["six_selected_rows"]]
    rows6=source_rows(h6,I6)
    rows8=source_rows(h8,I4+I8)
    rows10=source_rows(h10,I6+I10)
    rows14=source_rows(h14,I6+I10)
    assert rows14[0]==rows10[0]
    raw14={str(prime):rank(rows14,prime) for prime in PRIMES}
    lower14={str(prime):rank(rows6+rows10+rows14,prime) for prime in PRIMES}
    assert len(set(raw14.values()))==len(set(lower14.values()))==1
    increment=next(iter(lower14.values()))-6
    assert 0<=increment<=2
    branches={}
    for sign in ("plus","minus"):
        weighted=expand(I4+I8+I12,[int(item["weighted_source_numerators"][sign])
                                    for item in h12["records"]])
        assert all(weighted[index]==0 for index in I12)
        c_rows=[item["row"] for item in raw["branches"][sign]["C_witnesses"]]
        assert all(rank([[row[index] for index in I12] for row in c_rows],prime)==3
                   for prime in PRIMES)
        joint={str(prime):rank(c_rows+rows2+rows4+rows6+rows8+rows10+
                              [weighted]+rows14,prime) for prime in PRIMES}
        assert all(value==23+increment for value in joint.values())
        branches[sign]={"selected_necessary_rank":23+increment,
                        "selected_necessary_dimension":33-increment,
                        "three_prime_joint_ranks":joint,
                        "C_rank_three_on_first_h12_seven_columns":True}
    report={"schema":"p06-grade6-h14-two-row-necessary-binder-v1","passed":True,
            "source_channels":56,"h6_third_jet_indices":list(I6),
            "h10_second_jet_indices":list(I10),
            "literal_rows":h14["literal_rows"],
            "h14_two_row_raw_ranks":raw14,
            "first_h14_row_exactly_repeats_first_h10_row":True,
            "h6_h10_h14_joint_ranks":lower14,
            "h14_increment_over_selected_h12":increment,
            "complete_ambient_h13_correction":h14["complete_ambient_h13_correction"],
            "branches":branches,
            "input_sha256":{str(path.relative_to(ROOT)):sha(path) for path in paths},
            "scope":"Two archived full N1/N3/N5/N7/N9/N11/N13 correction-clean h14 literal rows, checked by independent forward and dual source evaluations, give selected necessary equations on h6 third and h10 second jets. The joint rank includes C_sigma and earlier h2 through h12 gates. This is not a complete h14 selector or grade-six parent exclusion."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),branches,flush=True)


if __name__=="__main__":
    main()
