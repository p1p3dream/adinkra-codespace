#!/usr/bin/env python3
"""Join five independently checked h8 rows to earlier grade-six gates."""

import json

from p06_grade6_full56_allcharge_remote_rank_v1 import modular_add
from p06_grade6_h4_first_jets_v1 import ROOT, P06, sha

RANK = P06 / "actual-image-curvature-fourform-grade6-full56-allcharge-remote-rank-v1.json"
H2 = P06 / "actual-image-curvature-fourform-grade6-h2-four-row-necessary-binder-v1.json"
H4 = P06 / "actual-image-curvature-fourform-grade6-h4-six-row-necessary-binder-v1.json"
H6_FORWARD = P06 / "actual-image-curvature-fourform-grade6-h6-three-reuse-forward-v1.json"
H6_BINDER = P06 / "actual-image-curvature-fourform-grade6-h6-three-row-necessary-binder-v1.json"
H8_FORWARD = P06 / "actual-image-curvature-fourform-grade6-h8-five-reuse-forward-preflight-v1.json"
H8_DUAL = P06 / "actual-image-curvature-fourform-grade6-h8-five-reuse-dual-independent-v1.json"
OUT = P06 / "actual-image-curvature-fourform-grade6-h8-five-row-necessary-binder-v1.json"
H2_INDICES = (25,26,27,43)
H4_INDICES = (14,15,16,17,18,37,38,39,49)
H6_INDICES = (5,6,7,8,9,10,28,29,30,31,32,33,44,45,46,47,52)
H8_INDICES = (2,3,19,20,21,22,40,41,50)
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


def main():
    assert not OUT.exists()
    paths = (RANK,H2,H4,H6_FORWARD,H6_BINDER,H8_FORWARD,H8_DUAL)
    raw,h2,h4,h6_forward,h6_binder,h8_forward,h8_dual = [json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in (raw,h2,h4,h6_forward,h6_binder,h8_forward,h8_dual))
    assert h8_dual["all_90_source_cells_forward_dual_equal"]
    assert tuple(h8_forward["h4_second_jet_indices"]) == H4_INDICES
    assert tuple(h8_forward["h8_first_jet_indices"]) == H8_INDICES
    assert h8_forward["literal_rows"] == h8_dual["literal_rows"]
    assert h8_forward["complete_raw_target_weight_columns_zero_per_row"] == {
        "N1":636,"N3":24484,"N5":186679,"N7":477743}
    h2_rows = [expand(H2_INDICES,item["source_numerators"])
               for item in h2["selected_rows"]]
    h4_rows = [expand(H4_INDICES,item["nine_source_numerators"])
               for item in h4["six_selected_rows"]]
    h6_rows = [expand(H6_INDICES,[item["row_numerators"][f"{inp}:{out}"]
                                  for item in h6_forward["records"]])
               for inp,out in h6_forward["literal_rows"]]
    active = H4_INDICES+H8_INDICES
    h8_rows = [expand(active,[item["row_numerators"][f"{inp}:{out}"]
                              for item in h8_forward["records"]])
               for inp,out in h8_forward["literal_rows"]]
    h8_raw_rank = {str(prime):rank(h8_rows,prime) for prime in PRIMES}
    h4_h8_rank = {str(prime):rank(h4_rows+h8_rows,prime) for prime in PRIMES}
    assert len(set(h8_raw_rank.values())) == len(set(h4_h8_rank.values())) == 1
    increment = next(iter(h4_h8_rank.values()))-6
    assert 0 <= increment <= 5
    untouched = [index for index in range(56)
                 if index not in set(H2_INDICES)|set(H4_INDICES)|set(H6_INDICES)|set(H8_INDICES)]
    assert len(untouched) == 17
    branches = {}
    for sign in ("plus","minus"):
        c_rows = [item["row"] for item in raw["branches"][sign]["C_witnesses"]]
        c_restricted = {str(prime):rank([[row[index] for index in untouched]
                                        for row in c_rows],prime) for prime in PRIMES}
        assert all(value==3 for value in c_restricted.values())
        joint = {str(prime):rank(c_rows+h2_rows+h4_rows+h6_rows+h8_rows,prime)
                 for prime in PRIMES}
        assert all(value==16+increment for value in joint.values())
        branches[sign] = {"selected_necessary_rank":16+increment,
                          "selected_necessary_dimension":40-increment,
                          "three_prime_joint_ranks":joint,
                          "C_rank_three_on_untouched_17_columns":c_restricted}
    report = {"schema":"p06-grade6-h8-five-row-necessary-binder-v1","passed":True,
              "source_channels":56,"h4_second_jet_indices":list(H4_INDICES),
              "h8_first_jet_indices":list(H8_INDICES),
              "literal_rows":h8_forward["literal_rows"],
              "h8_five_row_raw_ranks":h8_raw_rank,
              "h4_six_plus_h8_five_joint_ranks":h4_h8_rank,
              "h8_increment_over_h2_h4_h6":increment,
              "complete_ambient_h7_correction":h8_forward["complete_ambient_h7_correction"],
              "branches":branches,
              "input_sha256":{str(path.relative_to(ROOT)):sha(path) for path in paths},
              "scope":"Five archived complete N1/N3/N5/N7 correction-clean h8 literal rows, checked by independent forward and dual source evaluations, give selected necessary equations on h4 second jets and h8 first jets. The joint rank includes C_sigma and prior h2/h4/h6 rows. This is not a complete h8 selector or grade-six parent exclusion."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),branches,flush=True)


if __name__ == "__main__":
    main()
