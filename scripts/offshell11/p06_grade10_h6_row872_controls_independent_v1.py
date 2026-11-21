#!/usr/bin/env python3
"""Independent unrestricted W1/W3 controls for nine h6 full-output rows."""
from __future__ import annotations

from fractions import Fraction
import hashlib
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.argv = [sys.argv[0], "1"]
import p06_grade10_h6_row872_ambient_independent_v1 as ambient  # noqa: E402
from p06_grade10_h12_h11_lower_controls_independent_v1 import direct  # noqa: E402
from p06_selector_n6_radial_wedge_independent_audit import wedge  # noqa: E402
from p06_selector_n1_128_live_total768_unit_rows import inverse_phys  # noqa: E402
from p06_selector_split_to_unit_fock_adapter import load_h, ROTOR  # noqa: E402
from p06_selector_split_to_unit_physical_adapter_audit import physical_basis  # noqa: E402
from vector_grade14_transverse_scalar_coordinate_charge_dual import read_join, JOIN  # noqa: E402


P06 = ROOT / "docs/11d-offshell-work/P06"
PRODUCER = P06 / "actual-image-curvature-fourform-grade10-h6-nine-row-with872-controls-v1.json"
OUT = P06 / "actual-image-curvature-fourform-grade10-h6-row0-872-controls-independent-v1.json"
OUTPUTS = (296, 872, 536, 548, 578, 1058, 2066, 4106, 8198)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert not OUT.exists()
    producer = json.loads(PRODUCER.read_text())
    assert producer["passed"] and len(producer["controls"]) == 3
    rotor = load_h()
    inverse = inverse_phys(0, rotor)
    assert len(inverse) == 256
    _, join = read_join()
    radical_states = {radical for _, radical in inverse}
    assert len(radical_states) == 256
    results = []
    for word, expected in zip(((0,), (0, 1, 14), (0, 1, 6, 9, 14)), producer["controls"]):
        for radical in radical_states:
            a = dict(ambient.wick(word, radical))
            assert a == dict(wedge(word, radical)) == direct(word, radical)
        total = [[Fraction(0), Fraction(0)] for _ in OUTPUTS]
        contributors = 0
        for (active, radical), coefficient in inverse.items():
            right = join[52].get(active ^ 255)
            if right is None:
                continue
            parity = (-1 if (active & 0xaa).bit_count() & 1 else 1)
            parity *= -1 if active.bit_count() & 1 else 1
            for moved, step in ambient.wick(word, radical):
                for left_active, left in join[2].items():
                    state_row = physical_basis(left_active, moved, rotor)
                    values = [660 * state_row.get(output, 0) for output in OUTPUTS]
                    if not any(values):
                        continue
                    z = ambient.mul(right, left)
                    for j, value in enumerate(values):
                        total[j][0] += coefficient * parity * step * value * z[0]
                        total[j][1] += coefficient * parity * step * value * z[1]
                    contributors += 1
        assert contributors == expected["contributing_terms"] == 4
        values = [[str(x) for x in pair] for pair in total]
        assert values == expected["nine_literal_row_values"]
        assert values == expected["one_record_doubling_delta"]
        assert any(any(pair) for pair in total)
        results.append({"radical_word": list(word),
                        "physical_left_right": [2, 52],
                        "contributing_terms": contributors,
                        "nine_literal_row_values": values,
                        "one_record_doubling_delta": values,
                        "chevalley_wedge_direct_checks": len(radical_states)})
    result = {
        "schema": "p06-grade10-h6-row0-872-controls-independent-v1",
        "passed": True,
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in
                         (PRODUCER, JOIN, ROTOR)},
        "controls": results,
        "scope": "Independent direct Chevalley/Wick/wedge controls on unrestricted "
                 "W1, W3 and W5 physical tensors for all nine literal rows including row0-to872. All three responses "
                 "are nonzero and one-record coefficient doubling gives the same delta. "
                 "These tensors are outside the raw type768 target-weight correction basis.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
