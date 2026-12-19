#!/usr/bin/env python3
"""Exact Spin(11) weight-character count of W320 to three-form returns."""

from collections import Counter
import hashlib
import itertools
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
INJECTION = BASE / "w320_spatial_return_injection_v1.json"
OUT = BASE / "w320_a3_degree0_return_multiplicity_v1.json"
RHO2 = (9, 7, 5, 3, 1)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def tensor(left, right):
    output = Counter()
    for a, left_count in left.items():
        for b, right_count in right.items():
            output[tuple(x + y for x, y in zip(a, b))] += left_count * right_count
    return output


def alternant_multiplicity(character, exterior_degree):
    highest2 = tuple(2 if i < exterior_degree else 0 for i in range(5))
    total = nonzero_terms = positive_sum = negative_sum = 0
    for permutation in itertools.permutations(range(5)):
        inversions = sum(permutation[i] > permutation[j]
                         for i in range(5) for j in range(i + 1, 5))
        parity = -1 if inversions % 2 else 1
        for signs in itertools.product((-1, 1), repeat=5):
            weight = tuple(highest2[i] + RHO2[i] - signs[i] * RHO2[permutation[i]]
                           for i in range(5))
            count = character.get(weight, 0)
            if count:
                term = parity * math.prod(signs) * count
                total += term
                nonzero_terms += 1
                if term > 0:
                    positive_sum += term
                else:
                    negative_sum += term
    return [total, nonzero_terms, positive_sum, negative_sum]


def main():
    assert not OUT.exists()
    injection = json.loads(INJECTION.read_text())
    assert injection["passed"] and injection["rational_rank"] == 320
    spinor = Counter({tuple(signs): 1 for signs in itertools.product((-1, 1), repeat=5)})
    vector = Counter({(0, 0, 0, 0, 0): 1})
    for axis in range(5):
        for sign in (-2, 2):
            weight = [0] * 5
            weight[axis] = sign
            vector[tuple(weight)] = 1
    spinor_square = tensor(spinor, spinor)
    vector_spinor_square = tensor(vector, spinor_square)
    traceless_character = {
        weight: vector_spinor_square.get(weight, 0) - spinor_square.get(weight, 0)
        for weight in vector_spinor_square
    }
    assert all(value >= 0 for value in traceless_character.values())
    assert sum(spinor.values()) == 32 and sum(vector.values()) == 11
    assert sum(spinor_square.values()) == 1024
    assert sum(vector_spinor_square.values()) == 11264
    assert sum(traceless_character.values()) == 10240 == 32 * 320
    exterior = {}
    for degree in range(6):
        values = [alternant_multiplicity(character, degree)
                  for character in (spinor_square, vector_spinor_square,
                                    traceless_character)]
        assert values[0][0] == 1
        assert values[1][0] == (1 if degree == 0 else 2)
        assert values[2][0] == (0 if degree == 0 else 1)
        exterior[str(degree)] = values
    assert exterior["3"][2][0] == 1
    result = {
        "schema": "direct-p04-w320-a3-degree0-return-multiplicity-v1",
        "passed": True,
        "group": "Spin(11) type B5",
        "doubled_orthogonal_weight_coordinates": True,
        "spinor_weights": 32,
        "vector_weights": 11,
        "gamma_traceless_vector_spinor_dimension": 320,
        "spinor_tensor_gamma_traceless_character_dimension": 10240,
        "exterior_degree_multiplicities_spinor_square_then_vector_spinor_square_then_traceless": exterior,
        "three_form_return_multiplicity": 1,
        "nonzero_real_return_witness": "The archived BF_old P320 spatial return has rank 320 on W320 and hence has a nonzero three-form component.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (INJECTION, Path(__file__))},
        "scope": "Exact complex Spin(11) character multiplicity for degree-zero Lorentz-equivariant maps S tensor W320 to Lambda3 V, combined with a nonzero real BF_old P320 witness. Thus the real degree-zero return space is one-dimensional. Derivative-dependent, nonlocal, mixed-field or altered-category maps are not covered.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), exterior["3"])


if __name__ == "__main__":
    main()
