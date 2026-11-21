#!/usr/bin/env python3
"""Join three independently checked h10 rows to earlier grade-six gates."""

import json

from p06_grade6_full56_allcharge_remote_rank_v1 import modular_add
from p06_grade6_h4_first_jets_v1 import ROOT, P06, sha

RANK = P06 / "actual-image-curvature-fourform-grade6-full56-allcharge-remote-rank-v1.json"
H2 = P06 / "actual-image-curvature-fourform-grade6-h2-four-row-necessary-binder-v1.json"
H4 = P06 / "actual-image-curvature-fourform-grade6-h4-six-row-necessary-binder-v1.json"
H6_FORWARD = P06 / "actual-image-curvature-fourform-grade6-h6-three-reuse-forward-v1.json"
H8_FORWARD = P06 / "actual-image-curvature-fourform-grade6-h8-five-reuse-forward-preflight-v1.json"
H8_BINDER = P06 / "actual-image-curvature-fourform-grade6-h8-five-row-necessary-binder-v1.json"
H10_FORWARD = P06 / "actual-image-curvature-fourform-grade6-h10-three-reuse-forward-preflight-v1.json"
H10_DUAL = P06 / "actual-image-curvature-fourform-grade6-h10-three-reuse-dual-independent-v1.json"
OUT = P06 / "actual-image-curvature-fourform-grade6-h10-three-row-necessary-binder-v1.json"
H2_INDICES = (25,26,27,43)
H4_INDICES = (14,15,16,17,18,37,38,39,49)
H6_INDICES = (5,6,7,8,9,10,28,29,30,31,32,33,44,45,46,47,52)
H8_INDICES = (2,3,19,20,21,22,40,41,50)
H10_INDICES = (1,11,12,13,34,35,36,48,53,55)
PRIMES = (1000003,1000033,1000037)


def rank(rows,prime):
    basis = {}
    for row in rows:
        modular_add(row,basis,prime)
    return len(basis)


def expand(indices,values):
    row = [0]*56
    for index,value in zip(indices,values):
        row[index] = value
    return row


def source_rows(receipt,indices):
    assert len(receipt["records"]) == len(indices)
    assert [item["index"] for item in receipt["records"]] == list(indices)
    return [expand(indices,[item["row_numerators"][f"{inp}:{out}"]
                            for item in receipt["records"]])
            for inp,out in receipt["literal_rows"]]


def main():
    assert not OUT.exists()
    paths = (RANK,H2,H4,H6_FORWARD,H8_FORWARD,H8_BINDER,H10_FORWARD,H10_DUAL)
    raw,h2,h4,h6_forward,h8_forward,h8_binder,h10_forward,h10_dual = [
        json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in
               (raw,h2,h4,h6_forward,h8_forward,h8_binder,h10_forward,h10_dual))
    assert h10_dual["all_81_source_cells_forward_dual_equal"]
    assert tuple(h10_forward["h6_second_jet_indices"]) == H6_INDICES
    assert tuple(h10_forward["h10_first_jet_indices"]) == H10_INDICES
    assert h10_forward["literal_rows"] == h10_dual["literal_rows"]
    assert h10_forward["complete_raw_target_weight_columns_zero_per_row"] == {
        "N1":636,"N3":24484,"N5":186679,"N7":477743,"N9":477743}
    h2_rows = [expand(H2_INDICES,item["source_numerators"])
               for item in h2["selected_rows"]]
    h4_rows = [expand(H4_INDICES,item["nine_source_numerators"])
               for item in h4["six_selected_rows"]]
    h6_rows = source_rows(h6_forward,H6_INDICES)
    h8_rows = source_rows(h8_forward,H4_INDICES+H8_INDICES)
    h10_rows = source_rows(h10_forward,H6_INDICES+H10_INDICES)
    h10_raw_rank = {str(prime):rank(h10_rows,prime) for prime in PRIMES}
    h6_h10_rank = {str(prime):rank(h6_rows+h10_rows,prime) for prime in PRIMES}
    assert len(set(h10_raw_rank.values())) == len(set(h6_h10_rank.values())) == 1
    increment = next(iter(h6_h10_rank.values()))-3
    assert 0 <= increment <= 3
    untouched = [index for index in range(56)
                 if index not in set(H2_INDICES)|set(H4_INDICES)|set(H6_INDICES)|set(H8_INDICES)|set(H10_INDICES)]
    assert untouched == [0,4,23,24,42,51,54]
    branches = {}
    for sign in ("plus","minus"):
        c_rows = [item["row"] for item in raw["branches"][sign]["C_witnesses"]]
        c_restricted = {str(prime):rank([[row[index] for index in untouched]
                                        for row in c_rows],prime) for prime in PRIMES}
        assert all(value==3 for value in c_restricted.values())
        joint = {str(prime):rank(c_rows+h2_rows+h4_rows+h6_rows+h8_rows+h10_rows,prime)
                 for prime in PRIMES}
        assert all(value==19+increment for value in joint.values())
        branches[sign] = {"selected_necessary_rank":19+increment,
                          "selected_necessary_dimension":37-increment,
                          "three_prime_joint_ranks":joint,
                          "C_rank_three_on_untouched_7_columns":c_restricted}
    report = {"schema":"p06-grade6-h10-three-row-necessary-binder-v1","passed":True,
              "source_channels":56,"h6_second_jet_indices":list(H6_INDICES),
              "h10_first_jet_indices":list(H10_INDICES),
              "literal_rows":h10_forward["literal_rows"],
              "h10_three_row_raw_ranks":h10_raw_rank,
              "h6_three_plus_h10_three_joint_ranks":h6_h10_rank,
              "h10_increment_over_h2_h4_h6_h8":increment,
              "complete_ambient_h9_correction":h10_forward["complete_ambient_h9_correction"],
              "branches":branches,
              "input_sha256":{str(path.relative_to(ROOT)):sha(path) for path in paths},
              "scope":"Three archived full N1/N3/N5/N7/N9 correction-clean h10 literal rows, checked by independent forward and dual source evaluations, give selected necessary equations on h6 second jets and h10 first jets. The joint rank includes C_sigma and prior h2/h4/h6/h8 rows. This is not a complete h10 selector or grade-six parent exclusion."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),branches,flush=True)


if __name__ == "__main__":
    main()
