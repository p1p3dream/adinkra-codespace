#!/usr/bin/env python3
"""Separate exact Morita/Fock replay of three N4 unrestricted controls."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import p06_selector_n1_128_live_total768_unit_rows as inverse_api
import p06_selector_split_to_unit_physical_adapter_audit as adapter
import p06_selector_split_to_unit_fock_adapter as rotor_api
import vector_grade14_transverse_scalar_coordinate_charge_dual as split
from p06_grade16_h5_n4_early_hit import radial_w4

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
OUT = P06 / "actual-image-curvature-fourform-grade16-h5-n4-controls-independent-audit.json"
ROWS = ((1, 54817, 26898, 38433, -1),
        (2, 5864, 27070, 38635, -1),
        (3, 27031, 5739, 10647, 1))


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def complex_mul(x, y):
    return x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0]


def control_value(input_state, output_state, partner, partner_sign,
                  left, right, quad, rotor, join):
    inverse = inverse_api.inverse_phys(input_state, rotor)
    real = imag = 0
    for (active_in, radial_in), inverse_coefficient in inverse.items():
        right_covector = join[right].get(active_in ^ 255, (0, 0))
        if not any(right_covector):
            continue
        right_covector = tuple((-1 if (active_in & 0xaa).bit_count() & 1 else 1) * z
                               for z in right_covector)
        for radial_out, radial_step in radial_w4(tuple(quad), radial_in):
            for active_out, left_coefficient in join[left].items():
                unit = adapter.physical_basis(active_out, radial_out, rotor)
                row_value = 660 * (unit.get(output_state, 0)
                                   + partner_sign * unit.get(partner, 0))
                if row_value:
                    z = complex_mul(right_covector, left_coefficient)
                    factor = inverse_coefficient * radial_step * row_value
                    real += factor * z[0]
                    imag += factor * z[1]
    return real, imag


def main():
    _, join = split.read_join()
    rotor = rotor_api.load_h()
    entries = []
    inputs = {}
    for number, state, output, partner, sign in ROWS:
        path = P06 / f"actual-image-curvature-fourform-grade16-h5-n4-indexed-row{number}.json"
        receipt = json.loads(path.read_text())
        assert receipt["passed"] and receipt["full_raw_target_weight_basis_zero"]
        control = receipt["entries"][-1]["unrestricted_physical_tensor_positive_control"]
        value = control_value(state, output, partner, sign,
                              control["left_physical"], control["right_physical"],
                              control["radical_quadruple"], rotor, join)
        assert [str(x) for x in value] == control["exact_row"]
        assert value != (0, 0)
        entries.append({"row": number, "unit_input_output": [state, output],
                        "unrestricted_control": control, "replayed_exact_row": [str(x) for x in value]})
        inputs[str(path.relative_to(ROOT))] = sha(path)
    inputs[str(split.JOIN.relative_to(ROOT))] = sha(split.JOIN)
    receipt = {
        "schema": "p06-grade16-h5-n4-controls-independent-audit-v1",
        "passed": True,
        "entries": entries,
        "scope": "Separate exact Morita right-covector, inverse unit input, W4 and Fhat selected-row replay of one unrestricted positive control for each of three grade16 h5 N4 rows. Full raw weight-basis zeros are bound to the producer receipts, not independently rescanned here.",
        "input_sha256": inputs,
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), [entry["replayed_exact_row"] for entry in entries])


if __name__ == "__main__":
    main()
