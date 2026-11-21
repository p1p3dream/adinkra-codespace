#!/usr/bin/env python3
"""Complete unconstrained N1 Fhat row exclusion for grade22 selector h2."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import p06_grade24_h3_f1_probe as base
import p06_grade24_h3_right_q_type768_probe as gate
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
TARGET = BASE / "actual-image-curvature-fourform-grade22-common-parameter-selector-preflight.json"
RELATION = BASE / "actual-image-curvature-fourform-grade22-regular-relation-inventory.json"
OUT = BASE / "actual-image-curvature-fourform-grade22-h1-full-n1-row-exclusion.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    target_receipt = json.loads(TARGET.read_text())
    relation = json.loads(RELATION.read_text())
    assert target_receipt["passed"] and relation["passed"]
    assert target_receipt["h2_F_T_right_r"]["54817"] == [[26898, 93265920], [38433, -93265920]]
    assert target_receipt["h2_F_T_right_r"]["5864"] == [[27070, -41902080], [38635, 41902080]]
    pbw = base.load_pbw()
    states, starts, sizes, offsets, matrix = pbw
    inverse = {state: index for index, state in enumerate(states)}

    def fhat_entry(source_state: int, output_state: int) -> int:
        source_index = inverse[source_state]
        output_index = inverse[output_state]
        first = starts[source_index]
        if not first <= output_index < first + sizes[source_index]:
            return 0
        raw = matrix[offsets[source_index] + output_index - first]
        assert raw % 256 == 0
        return raw // 256 + (660 if output_index == source_index else 0)

    rows = []
    for input_state, output_state in ((54817, 26898), (5864, 27070),
                                      (5992, 27543), (5737, 5739)):
        radial = input_state & 255
        hits = []
        tested = 0
        for radical_generator in range(16):
            step, radial_output = cd.prime_act(radical_generator, radial)
            if not step:
                continue
            for active_output in range(256):
                source_state = (active_output << 8) | radial_output
                value = step * fhat_entry(source_state, output_state)
                tested += 1
                if value:
                    hits.append([active_output, radical_generator, value])
        rows.append({"input_state": input_state, "output_state": output_state,
                     "radial_input": radial, "source_basis_cells_tested": tested,
                     "nonzero_source_hits": hits})
    assert [len(row["nonzero_source_hits"]) for row in rows] == [0, 0, 0, 1]
    assert rows[3]["nonzero_source_hits"] == [[22, 14, 660]]
    # Independent direct PBW action checks at one forbidden and one control cell.
    for row in (rows[0], rows[3]):
        for active_output, radical_generator, expected in row["nonzero_source_hits"]:
            step, radial_output = cd.prime_act(radical_generator, row["radial_input"])
            source_state = (active_output << 8) | radial_output
            output, _ = gate.left_f_after_t({source_state: step}, pbw, inverse)
            assert output.get(row["output_state"], 0) == expected
    assert all(row["source_basis_cells_tested"] == 2048 for row in rows)
    receipt = {
        "schema": "p06-grade22-h1-full-n1-row-exclusion-v1",
        "passed": False,
        "raw_arithmetic_passed": True,
        "valid_selector_inference": False,
        "status": "UNDER_REVIEW_UNIT_FOCK_ADAPTER",
        "basis_gap": "The 8-bit prime_act tensor basis was fed directly into OMEGAPB1 unit Fock states. The sealed null Spin rotor sends formal r0 to (g0-g16)/sqrt(2), so direct identification of the tensor and unit bases is unproved. The zero rows are raw diagnostics, not a correction-space exclusion.",
        "common_parameter": target_receipt["source_relation"],
        "right_Q_order": "Fhat left times T times radical right",
        "source_module_tested": "Full unconstrained reduced N1 source S_active(256) tensor Lambda1(Rad16). Every right-active spectator covector is allowed separately through rank-one inverse Morita.",
        "source_dimension": 4096,
        "nonzero_source_basis_actions_per_selected_radial_column": 2048,
        "h1_regular_correction_degrees": [1],
        "rows": rows,
        "decisive_target": {"input_state": 54817, "output_state": 26898,
                            "coefficient": 93265920, "full_N1_source_row_zero": True},
        "right_spectator_argument": "For X=a y^T tensor r, the selected full Fock input u tensor v gives scalar y(u) times Fhat(a tensor r(v)). The complete a tensor r row is zero at v=33 and output26898, so every spectator y and every constrained subsource is zero there.",
        "nonvacuum_control": "At radial input105/output5739, active output22 and radical generator14 give exact Fhat coefficient660.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (TARGET, RELATION, base.PBW)},
        "scope": "Raw one-cell row diagnostic only. No selector obstruction follows until the tensor-to-unit Fock adapter is certified and the complete correction row is rerun.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
