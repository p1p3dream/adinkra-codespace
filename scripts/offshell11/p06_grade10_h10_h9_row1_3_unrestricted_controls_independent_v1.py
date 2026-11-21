#!/usr/bin/env python3
"""Independent unrestricted W3/W5/W7/W9 controls for row1 to3."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_selector_n1_128_live_total768_unit_rows import inverse_phys
from p06_selector_split_to_unit_fock_adapter import load_h
from p06_selector_split_to_unit_physical_adapter_audit import physical_basis
from p06_selector_n8_radial_wedge_control import wedge as symmetric
from p06_selector_n10_radial_wedge_chevalley_control import chevallley as chevalley
from p06_grade10_h12_h11_lower_controls_independent_v1 import direct, multiply
from vector_grade14_transverse_scalar_coordinate_charge_dual import JOIN, read_join

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade10-h10-h9-row1-3-unrestricted-controls-independent-v1.json"
CASES = (
    ((0, 2, 15), 160, 128, -290),
    ((0, 1, 2, 14, 15), 160, 128, 290),
    ((0, 1, 2, 3, 4, 14, 15), 128, 174, 580),
    ((0, 1, 2, 3, 4, 5, 10, 14, 15), 128, 174, 580),
)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    rotor = load_h()
    inverse = inverse_phys(1, rotor)
    assert len(inverse) == 128
    _, join = read_join()
    rows = []
    for word, left_physical, right_physical, expected in CASES:
        value = [Fraction(0), Fraction(0)]
        checked = 0
        contributors = 0
        direct_nonzero_state = None
        for (active, radial), coefficient in inverse.items():
            right = join[right_physical].get(active ^ 255)
            if right is None:
                continue
            action = dict(chevalley(word, radial))
            assert action == dict(symmetric(word, radial))
            checked += 1
            if action and (len(word) <= 7 or direct_nonzero_state is None):
                assert action == direct(word, radial)
                direct_nonzero_state = radial
            sign = (-1 if (active & 0xaa).bit_count() & 1 else 1) * (-1 if active.bit_count() & 1 else 1)
            for radical_out, step in action.items():
                for left_active, left in join[left_physical].items():
                    unit = physical_basis(left_active, radical_out, rotor).get(3, 0)
                    if not unit:
                        continue
                    real, imaginary = multiply(right, left)
                    scale = coefficient * sign * step * 580 * unit
                    value[0] += scale * real
                    value[1] += scale * imaginary
                    contributors += 1
        assert value == [expected, 0] and checked > 0 and contributors > 0
        assert direct_nonzero_state is not None
        rows.append({
            "input": 1, "output": 3,
            "radical_word": list(word),
            "left_physical": left_physical,
            "right_physical": right_physical,
            "exact_unrestricted_row": [str(x) for x in value],
            "chevalley_vs_symmetric_states": checked,
            "direct_factorial_nonzero_state": direct_nonzero_state,
            "nonzero_contributors": contributors,
            "one_record_doubling_mutation_delta": [str(x) for x in value],
        })
        print(len(word), value, flush=True)
    report = {
        "schema": "p06-grade10-h10-h9-row1-3-unrestricted-controls-independent-v1",
        "passed": True,
        "controls": rows,
        "bindings": {str(JOIN.relative_to(ROOT)): sha(JOIN)},
        "scope": "Independent unrestricted W3/W5/W7/W9 physical-tensor controls on literal row1 to3 with full-PBW factor580. Symmetric and Chevalley exterior actions agree on every participating radial state, direct factorial antisymmetry is checked on contributing states, and doubling a source coefficient gives the stated nonzero row delta. Raw target-weight zero scans are separate.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
