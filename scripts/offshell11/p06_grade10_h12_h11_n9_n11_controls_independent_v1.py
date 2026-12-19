#!/usr/bin/env python3
"""Independent unrestricted W9/W11 controls for h12 row0 to2."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_selector_n1_128_live_total768_unit_rows import inverse_phys
from p06_selector_split_to_unit_fock_adapter import load_h
from p06_selector_split_to_unit_physical_adapter_audit import physical_basis
from p06_selector_n8_radial_wedge_control import wedge as symmetric
from p06_selector_n10_radial_wedge_chevalley_control import chevallley as chevallley
from p06_grade10_h12_h11_lower_controls_independent_v1 import direct, multiply
from vector_grade14_transverse_scalar_coordinate_charge_dual import JOIN, read_join

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
CAR = BASE / "actual-image-selector-n10-radial-wedge-chevalley-control.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-h11-n9-n11-controls-independent-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert json.loads(CAR.read_text())["passed"]
    rotor = load_h()
    inverse = inverse_phys(0, rotor)
    assert len(inverse) == 256
    _, join = read_join()
    results = []
    for word, expected in (((0, 1, 2, 3, 4, 5, 6, 9, 14), 330),
                           ((0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 14), 330)):
        total = [Fraction(0), Fraction(0)]
        checked = 0
        nonzero_contributors = 0
        direct_checked_state = None
        for (active, radial), coefficient in inverse.items():
            right = join[52].get(active ^ 255)
            if right is None:
                continue
            action = dict(chevallley(word, radial))
            assert action == dict(symmetric(word, radial))
            checked += 1
            if len(word) == 9 and direct_checked_state is None and action:
                assert action == direct(word, radial)
                direct_checked_state = radial
            sign = (-1 if (active & 0xaa).bit_count() & 1 else 1) * (-1 if active.bit_count() & 1 else 1)
            for radical_out, step in action.items():
                for left_active, left in join[0].items():
                    value = physical_basis(left_active, radical_out, rotor).get(2, 0)
                    if not value:
                        continue
                    factor = coefficient * sign * step * 660 * value
                    real, imaginary = multiply(right, left)
                    total[0] += factor * real
                    total[1] += factor * imaginary
                    nonzero_contributors += 1
        assert total == [expected, 0] and checked > 0
        results.append({"input": 0, "output": 2, "radical_word": list(word),
                        "left_physical": 0, "right_physical": 52,
                        "exact_unrestricted_row": [str(x) for x in total],
                        "chevalley_vs_symmetric_states": checked,
                        "direct_factorial_state": direct_checked_state,
                        "nonzero_contributors": nonzero_contributors,
                        "one_record_doubling_mutation_delta": [str(x) for x in total]})
    assert results[0]["direct_factorial_state"] is not None
    report = {"schema": "p06-grade10-h12-h11-n9-n11-controls-independent-v1",
              "passed": True, "controls": results,
              "bindings": {str(path.relative_to(ROOT)): sha(path) for path in (CAR, JOIN)},
              "scope": "Independent symmetric 1/n exterior versus Chevalley Wick actions on every contributing radial state for unrestricted W9/W11 physical tensors on literal row0 to2. One nonzero W9 state also passes direct 9! antisymmetry. CAR is bound. These positive controls do not establish raw type768 correction-row vanishing or selector solvability."}
    assert not OUT.exists()
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
