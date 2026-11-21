#!/usr/bin/env python3
"""Six correction-clean height-four necessary equations on grade six."""

import hashlib
import json
from pathlib import Path

from p06_grade6_full56_allcharge_remote_rank_v1 import modular_add

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
RANK = P06 / "actual-image-curvature-fourform-grade6-full56-allcharge-remote-rank-v1.json"
H2 = P06 / "actual-image-curvature-fourform-grade6-h2-four-row-independent-binder-v1.json"
H2_ROWS = P06 / "actual-image-curvature-fourform-grade6-h2-four-row-necessary-binder-v1.json"
JETS = P06 / "actual-image-curvature-fourform-grade6-h4-first-jets-v1.json"
SIX = P06 / "actual-image-curvature-fourform-grade6-h4-six-reuse-dual-target-v1.json"
FIVE = P06 / "actual-image-curvature-fourform-grade6-h4-five-reuse-dual-target-v1.json"
FORWARD = P06 / "actual-image-curvature-fourform-grade6-h4-six-forward-independent-v1.json"
SIX_AMBIENT = P06 / "actual-image-curvature-fourform-grade10-h4-six-literal-row-reuse-independent-v1.json"
FIVE_AMBIENT = P06 / "actual-image-curvature-fourform-grade10-h4-combined-independent-audit-v1.json"
OUT = P06 / "actual-image-curvature-fourform-grade6-h4-six-row-necessary-binder-v1.json"
INDICES = (14,15,16,17,18,37,38,39,49)
SELECTED = ((0,1976),(0,2018),(54817,26898),(27031,5739),(6169,5739),(46241,27058))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    paths = (RANK,H2,H2_ROWS,JETS,SIX,FIVE,FORWARD,SIX_AMBIENT,FIVE_AMBIENT)
    rank,h2,h2rows,jets,six,five,forward,six_ambient,five_ambient = [
        json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in
               (rank,h2,h2rows,jets,six,five,forward,six_ambient,five_ambient))
    assert jets["h4_possible_indices_after_h2"] == list(INDICES)
    assert jets["other_surviving_channels_with_formula_floor_at_least_six"] == 43
    assert forward["all_54_forward_dual_cells_equal"]
    assert forward["selected_rows"] == [list(pair) for pair in SELECTED]
    assert six_ambient["complete_h3_raw_columns"] == {"N1":636,"N3":24484}
    assert [tuple(row) for row in six_ambient["literal_rows"]] == [
        (0,872),(0,920),(0,962),(0,1976),(0,2018),(0,2996)]
    assert five_ambient["ambient_correction_raw_columns_zero_per_row"] == {
        "N1":636,"N3":24484}
    assert [tuple(row) for row in five_ambient["h4_rows"]] == [
        (54817,26898),(5864,27070),(27031,5739),(6169,5739),(46241,27058)]
    source = {(row["input"],row["output"]):row["source_values"]
              for row in six["rows"]+five["rows"]}
    selected = []
    for inp,out in SELECTED:
        values = [source[inp,out][str(index)] for index in INDICES]
        selected.append({"input":inp,"output":out,"nine_source_numerators":values,
                         "ambient_N1_raw_columns_zero":636,
                         "ambient_N3_raw_columns_zero":24484})
    branches = {}
    for sign in ("plus","minus"):
        rows56 = [item["row"] for item in rank["branches"][sign]["C_witnesses"]]
        for row in h2rows["selected_rows"]:
            expanded = [0]*56
            for index,value in zip((25,26,27,43),row["source_numerators"]):
                expanded[index] = value
            rows56.append(expanded)
        assert len(rows56) == 7
        gains = []
        modular = {}
        for prime in (1000003,1000033,1000037):
            basis = {}
            for row in rows56:
                assert modular_add(row,basis,prime)
            for item in selected:
                expanded = [0]*56
                for index,value in zip(INDICES,item["nine_source_numerators"]):
                    expanded[index] = value
                assert modular_add(expanded,basis,prime)
            modular[str(prime)] = len(basis)
        assert all(value == 13 for value in modular.values())
        branches[sign] = {"selected_necessary_rank":13,
                          "selected_necessary_dimension":43,
                          "three_prime_ranks":modular}
    report = {"schema":"p06-grade6-h4-six-row-necessary-binder-v1","passed":True,
              "source_channels":56,"h4_active_source_indices":list(INDICES),
              "h4_actual_first_jet_rank":9,
              "six_selected_rows":selected,
              "all_54_source_cells_direct_forward_dual_equal":True,
              "complete_ambient_h3_correction":"N3+s*N1; 24484+636 raw type768 target-weight columns zero per selected row",
              "branches":branches,
              "input_sha256":{str(path.relative_to(ROOT)):sha(path) for path in paths},
              "scope":"Six correction-clean height-four necessary source equations on the full grade-six homogeneous strict regular-G4 family, after certified h2 eliminations. Their exact forward/dual source rows and inherited complete same-row ambient N3+sN1 zeros raise selected rank 7 to 13, leaving 43D in both branches. This is not a complete h4 selector or full grade-six exclusion."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),branches)


if __name__ == "__main__":
    main()
