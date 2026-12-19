#!/usr/bin/env python3
"""Independent B4 character inventory for the outer first-lift sectors."""

import hashlib
import itertools
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PRE = BASE / "theta12_lift_preflight.json"
OUT = BASE / "theta11_j6_theta12_k7_character_independent_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def exterior_characters():
    spin = list(itertools.product((-1, 1), repeat=4))
    out = [{(0, 0, 0, 0): 1}] + [{} for _ in range(7)]
    for weight in spin:
        for degree in range(7, 0, -1):
            for old, count in list(out[degree - 1].items()):
                new = tuple(old[i] + weight[i] for i in range(4))
                out[degree][new] = out[degree].get(new, 0) + count
    return out


def weyl_orbit():
    rho = (7, 5, 3, 1)
    out = []
    for permutation in itertools.permutations(range(4)):
        sign_perm = (-1) ** sum(
            permutation[i] > permutation[j] for i in range(4) for j in range(i + 1, 4)
        )
        for signs in itertools.product((-1, 1), repeat=4):
            determinant = sign_perm
            for value in signs:
                determinant *= value
            out.append((tuple(signs[i] * rho[permutation[i]] for i in range(4)), determinant))
    assert len(out) == 384
    return rho, out


def coefficient(characters, degrees, weight):
    left, right = (characters[degree] for degree in degrees)
    return sum(count * right.get(tuple(weight[i] - left_weight[i] for i in range(4)), 0)
               for left_weight, count in left.items())


def multiplicity(characters, degrees, highest, rho, weyl):
    return sum(sign * coefficient(characters, degrees,
                   tuple(highest[i] + rho[i] - shifted[i] for i in range(4)))
               for shifted, sign in weyl)


def main():
    assert not OUT.exists()
    pre = json.loads(PRE.read_text())
    assert pre["passed"]
    characters = exterior_characters()
    rho, weyl = weyl_orbit()
    target = {"16": (1, 1, 1, 1), "128": (3, 1, 1, 1)}
    source = {"36": (2, 2, 0, 0), "84": (2, 2, 2, 0), "126": (2, 2, 2, 2)}
    sectors = {}
    for name, degrees, types in (("theta11_j6", (6, 5), target),
                                  ("theta12_k7", (7, 5), source)):
        row = {}
        for label, highest in types.items():
            row[label] = {
                "weight_columns": coefficient(characters, degrees, highest),
                "highest_multiplicity": multiplicity(characters, degrees, highest, rho, weyl),
            }
        sectors[name] = row
    assert {key: item["highest_multiplicity"] for key, item in sectors["theta11_j6"].items()} == {
        "16": 24, "128": 65}
    assert {key: item["highest_multiplicity"] for key, item in sectors["theta12_k7"].items()} == {
        "36": 34, "84": 47, "126": 55}
    assert {key: item["highest_multiplicity"] for key, item in sectors["theta11_j6"].items()} == {
        key: pre["theta11_target_by_radical_degree"][5][key] for key in target}
    assert {key: item["highest_multiplicity"] for key, item in sectors["theta12_k7"].items()} == {
        key: pre["theta12_source_by_radical_degree"][5][key] for key in source}
    report = {
        "schema": "direct-theta11-j6-theta12-k7-character-independent-v1",
        "passed": True,
        "sectors": sectors,
        "physical_target_singlets": 4 * 24 + 2 * 65,
        "physical_correction_channels": 34 + 2 * 47 + 55,
        "tensor_factor_swap_sign": {"theta11_j6_to_j5": 1, "theta12_k7_to_k5": -1},
        "input_sha256": {str(PRE.relative_to(ROOT)): sha(PRE)},
        "scope": "Independent B4 Weyl-character inventory. Tensor-factor swap gives the same abstract highest multiplicities as the existing j5 and k5 sectors; exterior interchange carries the stated parity signs. No highest basis, physical pairing, correction image or lift rank is claimed.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
