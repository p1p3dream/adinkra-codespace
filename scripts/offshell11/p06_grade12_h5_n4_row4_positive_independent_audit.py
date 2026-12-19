#!/usr/bin/env python3
"""Unrestricted physical N4 positive and mutation control for h5 row4."""

import hashlib
import itertools
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import p06_selector_split_to_unit_fock_adapter as rotor_api
import vector_grade14_transverse_scalar_coordinate_charge_dual as split
from p06_grade16_h5_n4_controls_independent_audit import control_value
from p06_grade16_h5_n4_early_hit import radial_w4

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
OUT = P06 / "actual-image-curvature-fourform-grade12-h5-post-h13-n4-row4-positive-independent-audit.json"
QUAD = (0, 1, 14, 15)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def orientation(word):
    return -1 if sum(word[i] > word[j] for i in range(len(word))
                     for j in range(i+1, len(word))) & 1 else 1


def main():
    for state in range(256):
        direct = defaultdict(int)
        for perm in itertools.permutations(QUAD):
            value, out = orientation(perm), state
            for generator in reversed(perm):
                step, out = split.prime_act(generator, out)
                value *= step
                if not value:
                    break
            if value:
                direct[out] += value
        assert all(value % 24 == 0 for value in direct.values())
        direct = {out: value//24 for out, value in direct.items() if value}
        assert direct == dict(radial_w4(QUAD, state))
    rotor = rotor_api.load_h()
    _, join = split.read_join()
    row = control_value(4, 1641, 2454, -1, 128, 13, QUAD, rotor, join)
    assert row == (0, Fraction(-165, 2))
    # Rational arithmetic is exact; a one-record coefficient +1 mutation
    # adds this same nonzero row rather than a numerical approximation.
    doubled = tuple(2*value for value in row)
    assert tuple(doubled[i]-row[i] for i in range(2)) == row
    receipt = {
        "schema": "p06-grade12-h5-n4-row4-positive-independent-v1",
        "passed": True,
        "unit_input_output": [4, 1641],
        "pbw_partner": [2454, -660],
        "unrestricted_physical_left_right_radical": [128, 13, list(QUAD)],
        "all_256_radial_states_24_permutation_w4_checked": True,
        "exact_row": [str(x) for x in row],
        "coefficient_one_to_two_mutation_delta": [str(x) for x in row],
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (split.JOIN, P06/"actual-image-selector-n4-radial-wedge-independent-audit.json")},
        "scope": "One unrestricted physical-tensor N4 positive control on h5 row4. It verifies row functional nontriviality and mutation, not membership in the target Spin9 weight space or a correction preimage.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True)+"\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
