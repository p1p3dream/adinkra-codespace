#!/usr/bin/env python3
"""Independent Chevalley W7/W9/W11 unrestricted controls."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_h12_h11_lower_controls_independent_v1 import multiply
from p06_grade10_h14_n11_row2452_1641_independent_audit_v1 import wick
from p06_selector_n6_radial_wedge_independent_audit import wedge
from p06_selector_n1_128_live_total768_unit_rows import inverse_phys
from p06_selector_split_to_unit_fock_adapter import load_h
from p06_selector_split_to_unit_physical_adapter_audit import physical_basis
from vector_grade14_transverse_scalar_coordinate_charge_dual import read_join, JOIN


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRODUCER = BASE / "actual-image-curvature-fourform-grade10-h12-image-factor-unrestricted-controls-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-image-factor-controls-high-independent-v1.json"
WORDS = ((0, 1, 2, 3, 4, 5, 14),
         (0, 1, 2, 3, 4, 5, 6, 9, 14),
         (0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 14))
OUTPUTS = (2, 296, 386, 872, 920, 962, 1976, 2018, 32771)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    assert not OUT.exists()
    producer = json.loads(PRODUCER.read_text())
    assert producer["passed"]
    rotor = load_h()
    inverse = inverse_phys(0, rotor)
    assert len(inverse) == 256
    _, join = read_join()
    checks = []
    paths = [PRODUCER, JOIN]
    for sign in ("plus", "minus"):
        source = BASE / f"actual-image-curvature-fourform-grade10-h12-image-factor-n1-{sign}-independent-v1.json"
        paths.append(source)
        receipt = json.loads(source.read_text())
        weights = receipt["primitive_weights_reconstructed"]
        assert len(weights) == 9
        for word in WORDS:
            value = [Fraction(0), Fraction(0)]
            active_state_checks = contributors = 0
            for (active, radial), coefficient in inverse.items():
                right = join[52].get(active ^ 255)
                if right is None:
                    continue
                parity = (-1 if (active & 0xaa).bit_count() & 1 else 1) * (
                    -1 if active.bit_count() & 1 else 1)
                action = dict(wick(word, radial))
                assert action == dict(wedge(word, radial))
                active_state_checks += 1
                for radical_out, step in action.items():
                    for left_active, left in join[0].items():
                        basis = physical_basis(left_active, radical_out, rotor)
                        selected = sum(weight * basis.get(output, 0)
                                       for weight, output in zip(weights, OUTPUTS))
                        if selected:
                            factor = coefficient * parity * step * 660 * selected
                            real, imaginary = multiply(right, left)
                            value[0] += factor * real
                            value[1] += factor * imaginary
                            contributors += 1
            match = next(row for row in producer["controls"]
                         if row["branch"] == sign and row["radical_degree"] == len(word))
            assert [str(x) for x in value] == match["exact_unrestricted_weighted_output"]
            assert [str(x) for x in value] == match["one_record_doubling_delta"]
            assert any(value) and contributors == match["nonzero_contributors"]
            assert active_state_checks == 8
            checks.append({"branch": sign, "radical_degree": len(word),
                           "radical_word": list(word), "physical_left_right": [0, 52],
                           "chevalley_states": active_state_checks,
                           "nonzero_contributors": contributors,
                           "exact_weighted_output": [str(x) for x in value],
                           "one_record_doubling_delta": [str(x) for x in value]})
    report = {
        "schema": "p06-grade10-h12-image-factor-controls-high-independent-v1",
        "passed": True,
        "controls": checks,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
        "scope": "Independent Chevalley recursion and wedge backend agreement on every participating state for unrestricted W7/W9/W11 physical tensor controls, both sign branches, with nonzero values and doubling mutation. These tensors are outside the raw type768 ambient correction basis and do not imply selector compatibility."
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
