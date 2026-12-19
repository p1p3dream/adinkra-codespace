#!/usr/bin/env python3
"""Direct unrestricted W3/W5 controls for h12 charge-one row0 to2."""

import hashlib
import itertools
import json
import math
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from p06_selector_n1_128_live_total768_unit_rows import inverse_phys
from p06_selector_split_to_unit_fock_adapter import load_h
from p06_selector_split_to_unit_physical_adapter_audit import physical_basis
from p06_selector_n6_radial_wedge_independent_audit import wedge
from vector_grade14_transverse_scalar_coordinate_charge_dual import prime_act, read_join, JOIN

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-h11-lower-controls-independent-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def direct(word, state):
    result = defaultdict(int)
    for order in itertools.permutations(word):
        sign = -1 if sum(order[i] > order[j] for i in range(len(order))
                         for j in range(i + 1, len(order))) & 1 else 1
        target = state
        for generator in reversed(order):
            step, target = prime_act(generator, target)
            sign *= step
            if not sign:
                break
        if sign:
            result[target] += sign
    divisor = math.factorial(len(word))
    assert all(value % divisor == 0 for value in result.values())
    return {state: value // divisor for state, value in result.items() if value}


def multiply(left, right):
    return left[0] * right[0] - left[1] * right[1], left[0] * right[1] + left[1] * right[0]


def main():
    rotor = load_h()
    inverse = inverse_phys(0, rotor)
    assert len(inverse) == 256
    _, join = read_join()
    results = []
    for word, expected in (((0, 1, 14), 165), ((0, 1, 6, 9, 14), -165)):
        total = [Fraction(0), Fraction(0)]
        checked = 0
        nonzero_contributors = 0
        for (active, radial), coefficient in inverse.items():
            right = join[52].get(active ^ 255)
            if right is None:
                continue
            sign = (-1 if (active & 0xaa).bit_count() & 1 else 1) * (-1 if active.bit_count() & 1 else 1)
            action = direct(word, radial)
            assert action == dict(wedge(word, radial))
            checked += 1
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
        results.append({"input": 0, "output": 2,
                        "radical_word": list(word), "left_physical": 0,
                        "right_physical": 52, "exact_unrestricted_row": [str(x) for x in total],
                        "direct_permutation_checks": checked,
                        "nonzero_contributors": nonzero_contributors,
                        "one_record_doubling_mutation_delta": [str(x) for x in total]})
    report = {"schema": "p06-grade10-h12-h11-lower-controls-independent-v1",
              "passed": True, "controls": results,
              "bindings": {str(JOIN.relative_to(ROOT)): sha(JOIN)},
              "scope": "Independent direct 3!/5! antisymmetrized radical action and Morita/physical-row controls on unrestricted tensors for literal h12 input0 to full-Fhat output2. These tensors are outside the raw type768 correction weight basis. Zero on that basis is separate."}
    assert not OUT.exists()
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
