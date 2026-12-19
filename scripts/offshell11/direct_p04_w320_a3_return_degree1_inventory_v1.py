#!/usr/bin/env python3
"""Count momentum-linear W320 to old-three-form return channels."""

from collections import Counter
import hashlib
import itertools
import json
from pathlib import Path

from direct_p04_w320_a3_return_multiplicity_v1 import alternant_multiplicity, tensor

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
DEGREE0 = BASE / "w320_a3_degree0_return_multiplicity_v1.json"
OUT = BASE / "w320_a3_return_degree1_inventory_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    degree0 = json.loads(DEGREE0.read_text())
    assert degree0["passed"] and degree0["three_form_return_multiplicity"] == 1
    spinor = Counter({tuple(signs): 1 for signs in itertools.product((-1, 1), repeat=5)})
    vector = Counter({(0, 0, 0, 0, 0): 1})
    for axis in range(5):
        for sign in (-2, 2):
            weight = [0] * 5
            weight[axis] = sign
            vector[tuple(weight)] = 1
    spinor_square = tensor(spinor, spinor)
    vector_spinor_square = tensor(vector, spinor_square)
    traceless = {weight: count - spinor_square.get(weight, 0)
                 for weight, count in vector_spinor_square.items()}
    assert sum(traceless.values()) == 32 * 320
    linear = tensor(vector, traceless)
    assert sum(linear.values()) == 11 * 32 * 320
    count, terms, positive, negative = alternant_multiplicity(linear, 3)
    assert count == 3 and positive + negative == count
    result = {
        "schema": "direct-p04-w320-a3-return-degree1-inventory-v1",
        "passed": True,
        "degree_zero_return_channels": 1,
        "momentum_linear_return_channels": count,
        "weyl_alternant_nonzero_terms": terms,
        "weyl_alternant_positive_sum": positive,
        "weyl_alternant_negative_sum": negative,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (DEGREE0, Path(__file__))},
        "scope": "Exact Spin(11) character count Hom(S tensor W320 tensor V, Lambda3 V)=3. A momentum-linear return could combine with a momentum-independent auxiliary-to-W320 source at the same total degree as the archived reverse cross. Counts alone do not construct Clebsch maps, impose gauge descent, or solve closure.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), count)


if __name__ == "__main__":
    main()
