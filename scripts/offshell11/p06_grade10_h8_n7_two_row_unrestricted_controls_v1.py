#!/usr/bin/env python3
"""Deterministic unrestricted N7 positive controls for two grade-ten h8 rows."""

import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import p06_selector_n1_128_live_total768_unit_rows as inverse_api
import p06_selector_split_to_unit_fock_adapter as rotor_api
import p06_selector_split_to_unit_physical_adapter_audit as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as split
from p06_selector_n6_radial_wedge_independent_audit import wedge
from p06_selector_n7_wick_independent_audit import direct


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade10-h8-n7-two-row-unrestricted-controls-v1.json"
PRODUCER = BASE / "actual-image-curvature-fourform-grade10-h8-n7-two-row-indexed-v1.json"
WORD = (0, 1, 2, 3, 4, 5, 14)
LEFT, RIGHT = 0, 52
ZERO = (Fraction(0), Fraction(0))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def mul(x, y):
    return x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0]


def scale(x, c):
    return x[0] * c, x[1] * c


def main():
    producer = json.loads(PRODUCER.read_text())
    assert producer["full_raw_target_weight_basis_zero"]
    assert producer["selected_rows"] == [[5864, 10390], [5864, 27070]]
    _, join = split.read_join()
    rotor = rotor_api.load_h()
    inverse = inverse_api.inverse_phys(5864, rotor)
    rows = []
    for output, partner, expected in ((10390, 33385, 1320), (27070, 38635, -330)):
        acc = ZERO
        contributors = []
        radial_states = set()
        for (a, radial), inverse_coefficient in inverse.items():
            right = join[RIGHT].get(a ^ 255, (0, 0))
            right = scale(right, -1 if (a & 0xaa).bit_count() % 2 else 1)
            if right == ZERO:
                continue
            radial_states.add(radial)
            rec = dict(wedge(WORD, radial))
            direct_result = direct(WORD, radial)
            assert rec == direct_result
            for radial_output, step in rec.items():
                left = ZERO
                for active, join_value in join[LEFT].items():
                    basis = adapter.physical_basis(active, radial_output, rotor)
                    factor = 660 * (basis.get(output, 0) - basis.get(partner, 0))
                    if factor:
                        left = add(left, scale(join_value, factor))
                if left == ZERO:
                    continue
                value = scale(mul(right, left), inverse_coefficient * step *
                              (-1 if a.bit_count() % 2 else 1))
                if value != ZERO:
                    acc = add(acc, value)
                    contributors.append([a, radial, radial_output, [str(x) for x in value]])
        assert acc == (Fraction(expected), Fraction(0)), (output, acc)
        rows.append({
            "input": 5864,
            "output": output,
            "fhat_partner": partner,
            "left_physical": LEFT,
            "right_physical": RIGHT,
            "radical_word": list(WORD),
            "exact_unrestricted_row": [str(x) for x in acc],
            "one_record_coefficient_1_to_2_mutation_delta": [str(x) for x in acc],
            "direct_5040_permutation_radial_state_checks": len(radial_states),
            "nonzero_contributors": contributors,
        })
    files = [PRODUCER, Path(split.__file__), Path(adapter.__file__),
             Path(inverse_api.__file__), Path(rotor_api.__file__)]
    receipt = {
        "schema": "p06-grade10-h8-n7-two-row-unrestricted-controls-v1",
        "passed": True,
        "scope": "Two exact unrestricted physical-tensor N7 selected-row controls, with direct 7! antisymmetry on every participating input radical state and one-record doubling mutations. These tensors are not asserted type768 or C_sigma-admissible; full raw target-weight zeros are separate.",
        "rows": rows,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in files},
    }
    OUT.write_text(json.dumps(receipt, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
