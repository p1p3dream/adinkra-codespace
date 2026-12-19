#!/usr/bin/env python3
"""Unrestricted positive controls for the nine-output h12 image functional."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_h12_h11_lower_controls_independent_v1 import direct, multiply
from p06_selector_n1_128_live_total768_unit_rows import inverse_phys
from p06_selector_split_to_unit_fock_adapter import load_h
from p06_selector_split_to_unit_physical_adapter_audit import physical_basis
from p06_selector_n6_radial_wedge_independent_audit import wedge
from vector_grade14_transverse_scalar_coordinate_charge_dual import read_join, JOIN


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PREFLIGHT = BASE / "actual-image-curvature-fourform-grade10-h12-image-factor-n1-{sign}-preflight-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-image-factor-unrestricted-controls-v1.json"
WORDS = ((0,), (0, 1, 14), (0, 1, 6, 9, 14),
         (0, 1, 2, 3, 4, 5, 14),
         (0, 1, 2, 3, 4, 5, 6, 9, 14),
         (0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 14))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    rotor = load_h()
    inverse = inverse_phys(0, rotor)
    assert len(inverse) == 256
    _, join = read_join()
    results = []
    bindings = {str(JOIN.relative_to(ROOT)): sha(JOIN)}
    for sign in ("plus", "minus"):
        path = Path(str(PREFLIGHT).format(sign=sign))
        receipt = json.loads(path.read_text())
        assert receipt["passed"] and receipt["branch"] == sign
        outputs, weights = receipt["weighted_outputs"], receipt["primitive_weights"]
        assert len(outputs) == len(weights) == 9
        bindings[str(path.relative_to(ROOT))] = sha(path)
        for word in WORDS:
            total = [Fraction(0), Fraction(0)]
            checked = contributors = 0
            for (active, radial), coefficient in inverse.items():
                right = join[52].get(active ^ 255)
                if right is None:
                    continue
                parity = (-1 if (active & 0xaa).bit_count() & 1 else 1) * (-1 if active.bit_count() & 1 else 1)
                action = dict(wedge(word, radial))
                if len(word) <= 5:
                    assert action == direct(word, radial)
                    checked += 1
                for radical_out, step in action.items():
                    for left_active, left in join[0].items():
                        basis = physical_basis(left_active, radical_out, rotor)
                        selected = sum(weight * basis.get(output, 0)
                                       for weight, output in zip(weights, outputs))
                        if not selected:
                            continue
                        factor = coefficient * parity * step * 660 * selected
                        real, imaginary = multiply(right, left)
                        total[0] += factor * real
                        total[1] += factor * imaginary
                        contributors += 1
            results.append({"branch": sign, "radical_degree": len(word),
                            "radical_word": list(word), "left_physical": 0,
                            "right_physical": 52,
                            "exact_unrestricted_weighted_output": [str(x) for x in total],
                            "one_record_doubling_delta": [str(x) for x in total],
                            "direct_factorial_state_checks": checked,
                            "nonzero_contributors": contributors})
            print(sign, len(word), total, contributors, flush=True)
    assert any(any(Fraction(x) for x in row["exact_unrestricted_weighted_output"])
               for row in results)
    report = {
        "schema": "p06-grade10-h12-image-factor-unrestricted-controls-v1",
        "passed": True,
        "controls": results,
        "input_sha256": bindings,
        "scope": "Exact unrestricted physical tensor controls on the primitive integer nine-output h12 image-factoring functional for both sign branches. W1/W3/W5 use direct factorial action on every participating state; W7/W9/W11 use the separately audited Chevalley wedge recurrence. A nonzero control and its one-record doubling delta detect a vacuous row implementation. These tensors are outside the raw type768 correction weight basis and do not establish selector compatibility.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
