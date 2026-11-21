#!/usr/bin/env python3
"""Count degree-one W320 return channels and their spatial-kernel dimension."""

from collections import Counter
import hashlib
import itertools
import json
import math
from pathlib import Path

from direct_p04_w320_a3_return_multiplicity_v1 import tensor

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
DEGREE0 = BASE / "w320_a3_degree0_return_multiplicity_v1.json"
DEGREE1 = BASE / "w320_a3_return_degree1_inventory_v1.json"
OUT = BASE / "w320_a3_return_degree1_spatial_kernel_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def d5_multiplicity(character, exterior_degree):
    rho = (8, 6, 4, 2, 0)
    highest = tuple(2 if i < exterior_degree else 0 for i in range(5))
    total = nonzero = 0
    for permutation in itertools.permutations(range(5)):
        inversions = sum(permutation[i] > permutation[j]
                         for i in range(5) for j in range(i + 1, 5))
        parity = -1 if inversions % 2 else 1
        for signs in itertools.product((-1, 1), repeat=5):
            if math.prod(signs) != 1:
                continue
            weight = tuple(highest[i] + rho[i]
                           - signs[i] * rho[permutation[i]] for i in range(5))
            value = character.get(weight, 0)
            if value:
                total += parity * value
                nonzero += 1
    return total, nonzero


def main():
    assert not OUT.exists()
    degree0 = json.loads(DEGREE0.read_text())
    degree1 = json.loads(DEGREE1.read_text())
    assert degree0["passed"] and degree1["passed"]
    assert degree1["momentum_linear_return_channels"] == 3
    assert degree0["exterior_degree_multiplicities_spinor_square_then_vector_spinor_square_then_traceless"]["2"][2][0] == 1
    spinor = Counter({signs: 1 for signs in itertools.product((-1, 1), repeat=5)})
    vector = Counter({(0, 0, 0, 0, 0): 1})
    for axis in range(5):
        for sign in (-2, 2):
            weight = [0] * 5
            weight[axis] = sign
            vector[tuple(weight)] = 1
    spinor_square = tensor(spinor, spinor)
    vector_spinor_square = tensor(vector, spinor_square)
    source = {weight: count - spinor_square.get(weight, 0)
              for weight, count in vector_spinor_square.items()}
    assert all(count >= 0 for count in source.values())
    assert sum(source.values()) == 10240
    little_group = {str(degree): d5_multiplicity(source, degree)
                    for degree in range(5)}
    assert little_group["2"][0] == little_group["3"][0] == 4
    result = {
        "schema": "direct-p04-w320-a3-return-degree1-spatial-kernel-v1",
        "passed": True,
        "group": "Spin(11) with nonnull momentum stabilizer Spin(10)",
        "momentum_linear_covariant_return_dimension": 3,
        "degree_zero_two_form_return_dimension": 1,
        "pure_momentum_wedge_kernel_dimension": 1,
        "spatially_active_momentum_linear_return_dimension": 2,
        "little_group_spatial_exterior_multiplicities_0_to_4": little_group,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (DEGREE0, DEGREE1, Path(__file__))},
        "proof": "For a covariant degree-one return T(p): S tensor W320 to Lambda3 V, vanishing of its spatial projection at one nonnull p implies by covariance vanishing at all nonnull p. Thus p wedge T(p)=0 as a polynomial identity. Exactness of the polynomial Koszul complex in momentum degree one gives T(p)=p wedge U for a constant equivariant U: S tensor W320 to Lambda2 V. The latter Hom space has dimension one, and wedge with p is injective on constant U. Hence the spatial-evaluation kernel has dimension one and the spatially active quotient has dimension 3-1=2. The Spin(10) character gives a four-dimensional ambient spatial intertwiner space, consistent with this injection.",
        "scope": "Representation-theoretic dimension of spatially active momentum-linear W320-to-A3 return maps at nonnull momentum. This does not construct the two maps, solve the auxiliary source or gauge equations, or prove closure.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), result["spatially_active_momentum_linear_return_dimension"])


if __name__ == "__main__":
    main()
