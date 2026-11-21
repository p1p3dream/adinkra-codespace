#!/usr/bin/env python3
"""Bind three audited h6 rows to the full grade-six necessary rank."""

import json

from p06_grade6_full56_allcharge_remote_rank_v1 import modular_add
from p06_grade6_h4_first_jets_v1 import ROOT, P06, sha

RANK = P06 / "actual-image-curvature-fourform-grade6-full56-allcharge-remote-rank-v1.json"
H2 = P06 / "actual-image-curvature-fourform-grade6-h2-four-row-necessary-binder-v1.json"
H4 = P06 / "actual-image-curvature-fourform-grade6-h4-six-row-necessary-binder-v1.json"
JETS = P06 / "actual-image-curvature-fourform-grade6-h6-first-jets-v1.json"
FORWARD = P06 / "actual-image-curvature-fourform-grade6-h6-three-reuse-forward-v1.json"
DUAL = P06 / "actual-image-curvature-fourform-grade6-h6-three-reuse-dual-independent-v1.json"
OUT = P06 / "actual-image-curvature-fourform-grade6-h6-three-row-necessary-binder-v1.json"
H2_INDICES = (25,26,27,43)
H4_INDICES = (14,15,16,17,18,37,38,39,49)
H6_INDICES = (5,6,7,8,9,10,28,29,30,31,32,33,44,45,46,47,52)
PRIMES = (1000003,1000033,1000037)


def rank(rows, prime):
    basis = {}
    for row in rows:
        modular_add(row, basis, prime)
    return len(basis)


def expand(indices, values):
    row = [0] * 56
    for index, value in zip(indices, values):
        row[index] = value
    return row


def determinant3(a):
    return (a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])
            -a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])
            +a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0]))


def main():
    assert not OUT.exists()
    paths = (RANK,H2,H4,JETS,FORWARD,DUAL)
    raw,h2,h4,jets,forward,dual = [json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in (raw,h2,h4,jets,forward,dual))
    assert dual["all_51_source_cells_forward_dual_equal"]
    assert tuple(jets["h6_possible_indices_after_h2_h4"]) == H6_INDICES
    assert tuple(forward["source_indices"]) == H6_INDICES
    assert forward["literal_rows"] == dual["literal_rows"]
    assert forward["complete_raw_target_weight_columns_zero_per_row"] == {
        "N1":636,"N3":24484,"N5":186679}
    h6_rows = []
    for inp,out in forward["literal_rows"]:
        values = [item["row_numerators"][f"{inp}:{out}"]
                  for item in forward["records"]]
        h6_rows.append(values)
    minor = determinant3([[row[j] for j in range(3)] for row in h6_rows])
    assert minor != 0
    h6_ranks = {str(prime):rank(h6_rows,prime) for prime in PRIMES}
    assert all(value == 3 for value in h6_ranks.values())
    h2_rows = [expand(H2_INDICES,row["source_numerators"])
               for row in h2["selected_rows"]]
    h4_rows = [expand(H4_INDICES,row["nine_source_numerators"])
               for row in h4["six_selected_rows"]]
    h6_rows56 = [expand(H6_INDICES,row) for row in h6_rows]
    untouched = [index for index in range(56)
                 if index not in set(H2_INDICES)|set(H4_INDICES)|set(H6_INDICES)]
    assert len(untouched) == 26
    branches = {}
    for sign in ("plus","minus"):
        c_rows = [item["row"] for item in raw["branches"][sign]["C_witnesses"]]
        c_restricted = {str(prime):rank([[row[index] for index in untouched]
                                        for row in c_rows],prime) for prime in PRIMES}
        assert all(value == 3 for value in c_restricted.values())
        joint = {str(prime):rank(c_rows+h2_rows+h4_rows+h6_rows56,prime)
                 for prime in PRIMES}
        assert all(value == 16 for value in joint.values())
        branches[sign] = {"selected_necessary_rank":16,
                          "selected_necessary_dimension":40,
                          "three_prime_joint_ranks":joint,
                          "C_rank_three_on_untouched_26_columns":c_restricted}
    report = {"schema":"p06-grade6-h6-three-row-necessary-binder-v1","passed":True,
              "source_channels":56,"h6_active_source_indices":list(H6_INDICES),
              "literal_rows":forward["literal_rows"],
              "h6_three_by_three_minor_first_indices_5_6_7":str(minor),
              "h6_three_row_ranks":h6_ranks,
              "complete_ambient_h5_correction":forward["complete_ambient_h5_correction"],
              "branches":branches,
              "input_sha256":{str(path.relative_to(ROOT)):sha(path) for path in paths},
              "scope":"Three independently correction-clean h6 literal rows give three exact necessary source relations, checked by both forward and dual calculations. Together with C_sigma, h2 and six selected h4 rows, the selected rank is 16/56 in both branches. This is not the complete h6 selector or grade-six parent exclusion."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),branches,flush=True)


if __name__ == "__main__":
    main()
