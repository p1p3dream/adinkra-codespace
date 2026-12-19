#!/usr/bin/env python3
"""Direct N3/N5/N7 unrestricted controls on the two new h8 rows."""

from __future__ import annotations

import hashlib
import itertools
import json
import math
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import p06_selector_n1_128_live_total768_unit_rows as inverse_api
import p06_selector_split_to_unit_fock_adapter as rotor_api
import p06_selector_split_to_unit_physical_adapter_audit as physical
import vector_grade14_transverse_scalar_coordinate_charge_dual as split
from p06_selector_n6_radial_wedge_independent_audit import wedge


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
OUT = P06 / "actual-image-curvature-fourform-grade10-h8-new-row-unrestricted-controls-independent-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def direct(word, state):
    output = defaultdict(int)
    for permutation in itertools.permutations(word):
        sign = -1 if sum(permutation[i] > permutation[j] for i in range(len(word)) for j in range(i + 1, len(word))) & 1 else 1
        target = state
        for generator in reversed(permutation):
            step, target = split.prime_act(generator, target)
            sign *= step
            if not sign:
                break
        if sign:
            output[target] += sign
    divisor = math.factorial(len(word))
    assert all(x % divisor == 0 for x in output.values())
    return {state: x // divisor for state, x in output.items() if x}


def main():
    n7_path = P06 / "actual-image-curvature-fourform-grade10-h8-n7-two-row-unrestricted-controls-v1.json"
    lower_path = P06 / "actual-image-curvature-fourform-grade10-h8-n3-n5-two-row-unrestricted-controls-v1.json"
    n7, lower = [json.loads(p.read_text()) for p in (n7_path, lower_path)]
    assert n7["passed"] and lower["passed"]
    controls = n7["rows"] + lower["rows"]
    assert len(controls) == 6
    _, join = split.read_join()
    rotor = rotor_api.load_h()
    inverse = inverse_api.inverse_phys(5864, rotor)
    reverse = {10390: (33385, -1), 27070: (38635, -1)}
    results = []
    for item in controls:
        assert item["input"] == 5864 and item["left_physical"] == 0 and item["right_physical"] == 52
        output = item["output"]
        partner, partner_sign = reverse[output]
        word = tuple(item["radical_word"])
        assert len(word) in (3, 5, 7)
        total = [Fraction(0), Fraction(0)]
        checks = 0
        contributing = 0
        for (active, radial), coefficient in inverse.items():
            right = join[52].get(active ^ 255)
            if right is None:
                continue
            sign = (-1 if (active & 0xaa).bit_count() & 1 else 1) * (-1 if active.bit_count() & 1 else 1)
            actions = direct(word, radial)
            assert actions == dict(wedge(word, radial))
            checks += 1
            for radical_out, step in actions.items():
                for left_active, left in join[0].items():
                    image = physical.physical_basis(left_active, radical_out, rotor)
                    row = 660 * (image.get(output, 0) + partner_sign * image.get(partner, 0))
                    if not row:
                        continue
                    x = coefficient * sign * step * row
                    total[0] += x * (right[0] * left[0] - right[1] * left[1])
                    total[1] += x * (right[0] * left[1] + right[1] * left[0])
                    contributing += 1
        expected = [Fraction(x) for x in item["exact_unrestricted_row"]]
        assert total == expected and total != [0, 0]
        assert checks == item["direct_permutation_radial_state_checks"] if "direct_permutation_radial_state_checks" in item else checks == item["direct_5040_permutation_radial_state_checks"]
        assert contributing == len(item["nonzero_contributors"])
        assert [Fraction(x) for x in item["one_record_coefficient_1_to_2_mutation_delta"]] == total
        results.append({"output": output, "radical_degree": len(word), "value": [str(x) for x in total], "direct_permutation_checks": checks, "nonzero_contributors": contributing, "doubling_mutation_delta": [str(x) for x in total]})
        print(output, len(word), total, flush=True)
    report = {
        "schema": "p06-grade10-h8-new-row-unrestricted-controls-independent-v1",
        "passed": True,
        "scope": "Separate direct factorial-permutation and normalized Chevalley recurrence on every participating radical state for unrestricted N3/N5/N7 physical-tensor rows5864-to-10390/27070. Exact full PBW Fhat partner signs and one-record doubling controls. These controls lie outside the target-weight raw correction basis and certify nontrivial row functionals, not selector solvability.",
        "controls": results,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (n7_path, lower_path, split.JOIN)},
    }
    assert not OUT.exists(), OUT
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
