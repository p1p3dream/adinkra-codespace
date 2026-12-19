#!/usr/bin/env python3
"""Unrestricted N3/N5 controls on two new grade-ten h8 literal rows."""

import hashlib
import itertools
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import p06_selector_n1_128_live_total768_unit_rows as inverse_api
import p06_selector_split_to_unit_fock_adapter as rotor_api
import p06_selector_split_to_unit_physical_adapter_audit as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as split
from p06_selector_n6_radial_wedge_independent_audit import wedge


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade10-h8-n3-n5-two-row-unrestricted-controls-v1.json"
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


def direct(word, state):
    out = defaultdict(int)
    for permutation in itertools.permutations(word):
        parity = sum(permutation[i] > permutation[j]
                     for i in range(len(word)) for j in range(i + 1, len(word))) % 2
        factor = -1 if parity else 1
        target = state
        for generator in reversed(permutation):
            step, target = split.prime_act(generator, target)
            factor *= step
            if not factor:
                break
        if factor:
            out[target] += factor
    denominator = 6 if len(word) == 3 else 120
    assert all(value % denominator == 0 for value in out.values())
    return {state: value // denominator for state, value in out.items() if value}


def main():
    _, join = split.read_join()
    rotor = rotor_api.load_h()
    inverse = inverse_api.inverse_phys(5864, rotor)
    results = []
    for word, expect_10390, expect_27070 in (
        ((0, 1, 14), -660, 165),
        ((0, 1, 2, 4, 7), 1320, -330),
    ):
        for output, partner, expected in ((10390, 33385, expect_10390),
                                          (27070, 38635, expect_27070)):
            acc = ZERO
            checked = set()
            contributors = []
            for (a, radial), inverse_coefficient in inverse.items():
                right = scale(join[RIGHT].get(a ^ 255, (0, 0)),
                              -1 if (a & 0xaa).bit_count() % 2 else 1)
                if right == ZERO:
                    continue
                checked.add(radial)
                rec = dict(wedge(word, radial))
                assert rec == direct(word, radial)
                for radial_output, step in rec.items():
                    left = ZERO
                    for active, join_value in join[LEFT].items():
                        basis = adapter.physical_basis(active, radial_output, rotor)
                        factor = 660 * (basis.get(output, 0) - basis.get(partner, 0))
                        if factor:
                            left = add(left, scale(join_value, factor))
                    if left != ZERO:
                        value = scale(mul(right, left), inverse_coefficient * step *
                                      (-1 if a.bit_count() % 2 else 1))
                        if value != ZERO:
                            acc = add(acc, value)
                            contributors.append([a, radial, radial_output, [str(x) for x in value]])
            assert acc == (Fraction(expected), Fraction(0)), (word, output, acc)
            results.append({
                "input": 5864,
                "output": output,
                "radical_degree": len(word),
                "radical_word": list(word),
                "left_physical": LEFT,
                "right_physical": RIGHT,
                "exact_unrestricted_row": [str(x) for x in acc],
                "one_record_coefficient_1_to_2_mutation_delta": [str(x) for x in acc],
                "direct_permutation_radial_state_checks": len(checked),
                "nonzero_contributors": contributors,
            })
    files = [Path(split.__file__), Path(adapter.__file__),
             Path(inverse_api.__file__), Path(rotor_api.__file__)]
    receipt = {
        "schema": "p06-grade10-h8-n3-n5-two-row-unrestricted-controls-v1",
        "passed": True,
        "scope": "Four exact unrestricted N3/N5 physical-tensor selected-row controls with direct 3! or 5! antisymmetry and one-record doubling mutations. These tensors are not asserted type768 or C_sigma-admissible; full raw target-weight zero scans are separate.",
        "rows": results,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in files},
    }
    OUT.write_text(json.dumps(receipt, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
