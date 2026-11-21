#!/usr/bin/env python3
"""Independent dual and ambient audit of the four grade-six h2 equations."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade6_h2_four_row_necessary_binder_v1 import determinant
from p06_grade6_full56_allcharge_remote_rank_v1 import modular_add

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = P06 / "actual-image-curvature-fourform-grade6-h2-four-row-necessary-binder-v1.json"
DUAL = P06 / "actual-image-curvature-fourform-grade6-h2-input0-dual-independent-v1.json"
N1 = P06 / "actual-image-curvature-fourform-grade6-h2-input0-n1-independent-v1.json"
JETS = P06 / "actual-image-curvature-fourform-grade6-h2-first-jets-v2.json"
RANK = P06 / "actual-image-curvature-fourform-grade6-full56-allcharge-remote-rank-v1.json"
OUT = P06 / "actual-image-curvature-fourform-grade6-h2-four-row-independent-binder-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    primary,dual,n1,jets,rank = [json.loads(path.read_text())
                                 for path in (PRIMARY,DUAL,N1,JETS,RANK)]
    assert all(item["passed"] for item in (primary,dual,n1,jets,rank))
    assert jets["h2_possible_indices"] == [25,26,27,43]
    assert [item["radical_degree"] for item in jets["records"]] == [2,2,2,0]
    assert len(dual["rows"]) == 4
    rows = []
    for direct,independent in zip(primary["selected_rows"],dual["rows"]):
        assert (direct["input"],direct["output"]) == (independent["input"],independent["output"])
        values = [independent["source_values"][str(index)] for index in (25,26,27,43)]
        assert values == direct["source_numerators"]
        rows.append(values)
    minor = determinant(rows)
    assert minor == int(primary["h2_four_source_numerator_determinant"]) != 0
    n1_rows = [item for item in n1["entries"] if "sector" in item]
    controls = [item for item in n1["entries"]
                if "unrestricted_physical_tensor_positive_control" in item]
    assert len(n1_rows) == 20 and len(controls) == 4
    assert all(item["first_nonzero_raw_weight_basis"] is None for item in n1_rows)
    assert all(item["unrestricted_physical_tensor_positive_control"]["exact_row"] != ["0","0"]
               for item in controls)
    for output in (4082,6122,7100,8186):
        selected = [item for item in n1_rows if item["unit_output"] == output]
        assert [item["target_weight_columns_scanned_until_first_hit"]
                for item in selected] == [24,63,63,135,351]
    branches = {}
    for sign in ("plus","minus"):
        rows56 = [item["row"] for item in rank["branches"][sign]["C_witnesses"]]
        for values in rows:
            full = [0]*56
            for index,value in zip((25,26,27,43),values):
                full[index] = value
            rows56.append(full)
        modular = {}
        for prime in (1000003,1000033,1000037):
            basis = {}
            for row in rows56:
                assert modular_add(row,basis,prime)
            modular[str(prime)] = len(basis)
        assert all(value == 7 for value in modular.values())
        branches[sign] = {"selected_rank":7,"selected_necessary_dimension":49,
                          "three_prime_ranks":modular}
    report = {"schema":"p06-grade6-h2-four-row-independent-binder-v1","passed":True,
              "h2_four_source_numerator_determinant":str(minor),
              "all_four_h2_coefficients_forced_zero":True,
              "independent_dual_matches_full_forward":True,
              "independent_ambient_N1_zero_rows":4,
              "ambient_raw_columns_per_row":636,
              "unrestricted_nonzero_controls":4,
              "branches":branches,
              "input_sha256":{str(path.relative_to(ROOT)):sha(path)
                              for path in (PRIMARY,DUAL,N1,JETS,RANK)},
              "scope":"Independent exact dual source responses, complete independent 636-column N1 ambient zero replays with nonzero unrestricted controls, and three-prime C+h2 rank audit. This certifies four necessary grade-six h2 coefficient eliminations; higher heights, mixed grades and irreducibility remain open."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),minor)


if __name__ == "__main__":
    main()
