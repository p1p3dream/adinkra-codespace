#!/usr/bin/env python3
"""Independent unrestricted W11/W13 controls on row27031 to5739."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_selector_n1_128_live_total768_unit_rows import inverse_phys
from p06_selector_split_to_unit_fock_adapter import load_h
from p06_selector_split_to_unit_physical_adapter_audit import physical_basis
from p06_selector_n8_radial_wedge_control import wedge as symmetric
from p06_selector_n10_radial_wedge_chevalley_control import chevallley as chevalley
from p06_grade10_h12_h11_lower_controls_independent_v1 import multiply
from vector_grade14_transverse_scalar_coordinate_charge_dual import JOIN, read_join

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
CAR = BASE / "actual-image-selector-n10-radial-wedge-chevalley-control.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h14-h13-row27031-5739-unrestricted-controls-independent-v1.json"
CASES = (
    ((0, 1, 2, 3, 4, 5, 6, 8, 11, 14, 15), 128, 194, 5280),
    ((0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 14, 15), 128, 174, -2640),
)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    assert json.loads(CAR.read_text())["passed"]
    rotor = load_h()
    inverse = inverse_phys(27031, rotor)
    assert len(inverse) == 128
    _, join = read_join()
    results = []
    for word, left_physical, right_physical, expected in CASES:
        total = [Fraction(0), Fraction(0)]
        checked = 0
        contributing = 0
        for (active, radial), coefficient in inverse.items():
            right = join[right_physical].get(active ^ 255)
            if right is None:
                continue
            action = dict(chevalley(word, radial))
            assert action == dict(symmetric(word, radial))
            checked += 1
            sign = (-1 if (active & 0xaa).bit_count() & 1 else 1) * (-1 if active.bit_count() & 1 else 1)
            for radical_out, step in action.items():
                for left_active, left in join[left_physical].items():
                    physical = physical_basis(left_active, radical_out, rotor)
                    value = physical.get(5739, 0) + physical.get(10647, 0)
                    if not value:
                        continue
                    real, imaginary = multiply(right, left)
                    factor = coefficient * sign * step * 660 * value
                    total[0] += factor * real
                    total[1] += factor * imaginary
                    contributing += 1
        assert checked > 0 and contributing > 0
        assert total == [expected, 0]
        results.append({"unit_input_output": [27031, 5739],
                        "radical_word": list(word),
                        "left_physical": left_physical,
                        "right_physical": right_physical,
                        "exact_unrestricted_row": [str(x) for x in total],
                        "chevalley_vs_symmetric_states": checked,
                        "nonzero_contributors": contributing,
                        "one_record_doubling_mutation_delta": [str(x) for x in total]})
        print(len(word), total, flush=True)
    report = {"schema": "p06-grade10-h14-h13-row27031-5739-unrestricted-controls-independent-v1",
              "passed": True, "controls": results,
              "bindings": {str(path.relative_to(ROOT)): sha(path) for path in (CAR, JOIN)},
              "scope": "Independent unrestricted W11/W13 physical-tensor controls on literal full-PBW row27031 to5739. Two distinct exact exterior recurrences agree on every participating radial state and the CAR control is bound; row values and one-record coefficient-doubling mutations are nonzero. Direct 11!/13! enumeration is not claimed. Raw target-weight zero scans are separate."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
