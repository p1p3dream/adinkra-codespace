#!/usr/bin/env python3
"""Direct unrestricted N7 correction-row control at h8."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import p06_selector_n1_128_live_total768_unit_rows as inverse_api
import p06_selector_split_to_unit_fock_adapter as rotor_api
import p06_selector_split_to_unit_physical_adapter_audit as physical
import vector_grade14_transverse_scalar_coordinate_charge_dual as split
from p06_selector_n6_radial_wedge_independent_audit import wedge
from p06_selector_n7_radial_wedge_audit import direct

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
OUT = P06 / "actual-image-selector-grade14-h8-n7-positive-control-row54817.json"
ROW = (54817, 26898, 38433)
LEFT, RIGHT, WORD = 4, 52, (0, 1, 2, 3, 12, 13, 14)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    _, join = split.read_join()
    rotor = rotor_api.load_h()
    inverse = inverse_api.inverse_phys(ROW[0], rotor)
    total = [Fraction(0), Fraction(0)]
    contributions = 0
    wedge_checks = 0
    for (active, radial), coefficient in inverse.items():
        y = join[RIGHT].get(active ^ 255)
        if y is None:
            continue
        charge_sign = -1 if (active & 0xaa).bit_count() & 1 else 1
        graded = -1 if active.bit_count() & 1 else 1
        outputs = direct(WORD, radial)
        assert outputs == dict(wedge(WORD, radial))
        wedge_checks += 1
        for radial_out, step in outputs.items():
            for left_active, z in join[LEFT].items():
                basis = physical.physical_basis(left_active, radial_out, rotor)
                frow = 660 * (basis.get(ROW[1], 0) - basis.get(ROW[2], 0))
                if not frow:
                    continue
                factor = coefficient * charge_sign * graded * step * frow
                total[0] += factor * (y[0] * z[0] - y[1] * z[1])
                total[1] += factor * (y[0] * z[1] + y[1] * z[0])
                contributions += 1
    assert total == [660, 0] and wedge_checks and contributions
    receipt = {"schema": "p06-grade14-h8-n7-positive-control-v1", "passed": True,
               "unit_input_output": [ROW[0], ROW[1]], "fhat_partner": ROW[2],
               "left_physical": LEFT, "right_physical": RIGHT,
               "radical_word": list(WORD), "exact_row": [str(x) for x in total],
               "direct_5040_permutation_wedge_checks": wedge_checks,
               "direct_contributions": contributions,
               "input_sha256": {str(Path(split.__file__).relative_to(ROOT)): sha(Path(split.__file__))},
               "scope": "Direct unrestricted physical-tensor N7 positive control on one selected h8 row. It validates that the row functional is nontrivial; this tensor is not asserted type768, C_sigma-admissible, or O-integral."}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
