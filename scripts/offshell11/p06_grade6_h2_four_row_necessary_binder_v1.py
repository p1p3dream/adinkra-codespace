#!/usr/bin/env python3
"""Four correction-free first-height-two necessary source equations."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade6_full56_allcharge_remote_rank_v1 import modular_add

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = P06 / "actual-image-curvature-fourform-grade6-full56-source-manifest-v1.json"
RANK = P06 / "actual-image-curvature-fourform-grade6-full56-allcharge-remote-rank-v1.json"
SPARSE = P06 / "actual-image-curvature-fourform-grade6-full56-sparse-independent-v1.json"
JETS = P06 / "actual-image-curvature-fourform-grade6-h2-first-jets-v2.json"
TARGET = P06 / "actual-image-curvature-fourform-grade6-h2-input0-full-output-v1.json"
N1 = P06 / "actual-image-curvature-fourform-grade6-h2-input0-n1-raw-screen-v1.json"
OUT = P06 / "actual-image-curvature-fourform-grade6-h2-four-row-necessary-binder-v1.json"
INDICES = (25,26,27,43)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def determinant(rows):
    matrix = [[Fraction(value) for value in row] for row in rows]
    result = Fraction(1)
    for column in range(len(matrix)):
        pivot = next((row for row in range(column,len(matrix))
                      if matrix[row][column]),None)
        assert pivot is not None
        if pivot != column:
            matrix[column],matrix[pivot] = matrix[pivot],matrix[column]
            result = -result
        value = matrix[column][column]
        result *= value
        for row in range(column+1,len(matrix)):
            factor = matrix[row][column]/value
            matrix[row] = [a-factor*b for a,b in zip(matrix[row],matrix[column])]
    assert result.denominator == 1
    return result.numerator


def main():
    assert not OUT.exists()
    manifest,rank,sparse,jets,target,n1 = [json.loads(path.read_text())
                                          for path in (MANIFEST,RANK,SPARSE,JETS,TARGET,N1)]
    assert all(item["passed"] for item in (manifest,rank,sparse,jets,target,n1))
    assert manifest["complete_source_channels"] == 56
    assert jets["h2_possible_indices"] == list(INDICES)
    assert jets["other_channels_with_formula_floor_at_least_four"] == 52
    assert target["source_indices"] == list(INDICES)
    assert target["input0_source_rank_two_primes"] == {
        "1000000007":4,"2147483647":4}
    assert [entry["output"] for entry in target["rank_witnesses"]] == [4082,6122,7100,8186]
    assert all(entry["input"] == 0 for entry in target["rank_witnesses"])
    assert [entry["output"] for entry in n1["rows"]] == [4082,6122,7100,8186]
    assert all(entry["input"] == 0 and entry["raw_weight_counts"] == [24,63,63,135,351]
               and entry["nonzero_by_sector"] == [0,0,0,0,0]
               and entry["fhat_input_support"] == {str(entry["output"]):660}
               for entry in n1["rows"])
    four = [entry["four_source_values"] for entry in target["rank_witnesses"]]
    minor = determinant(four)
    assert minor
    full_rows = []
    for row in four:
        expanded = [0]*56
        for index,value in zip(INDICES,row):
            expanded[index] = value
        full_rows.append(expanded)
    branches = {}
    for sign in ("plus","minus"):
        c = rank["branches"][sign]["C_witnesses"]
        assert len(c) == sparse["branches"][sign]["C_exact_rank"] == 3
        values = [item["row"] for item in c] + full_rows
        ranks = {}
        for prime in (1000003,1000033,1000037):
            basis = {}
            for row in values:
                assert modular_add(row,basis,prime)
            ranks[str(prime)] = len(basis)
        assert all(value == 7 for value in ranks.values())
        branches[sign] = {"C_rank":3,"h2_rank_after_C":7,
                          "selected_necessary_source_dimension":49,
                          "joint_modular_ranks":ranks}
    report = {"schema":"p06-grade6-h2-four-row-necessary-binder-v1","passed":True,
              "source_channels":56,"h2_active_source_indices":list(INDICES),
              "source_radical_degrees":[item["radical_degree"] for item in jets["records"]],
              "selected_rows":[{"input":0,"output":item["output"],
                                "source_numerators":item["four_source_values"],
                                "ambient_N1_raw_target_weight_columns_zero":636}
                               for item in target["rank_witnesses"]],
              "h2_four_source_numerator_determinant":str(minor),
              "all_four_h2_coefficients_forced_zero":True,
              "branches":branches,
              "input_sha256":{str(path.relative_to(ROOT)):sha(path)
                              for path in (MANIFEST,RANK,SPARSE,JETS,TARGET,N1)},
              "scope":"Four correction-free height-two necessary equations in the complete 56-channel homogeneous grade-six strict regular-G4 source at p=z. Full 636-column raw N1 ambient zero per row makes the selected source outputs necessary, and their 4x4 determinant kills all four first-height source coefficients. The selected C+h2 rank is seven, leaving 49 dimensions; higher heights, mixed grades and irreducibility remain open."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),minor,branches)


if __name__ == "__main__":
    main()
