#!/usr/bin/env python3
"""Minuscule Spin(11) inventory for a first-D constraint on the 330 parent."""
import hashlib
import itertools
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import vector_scalar_grade_inventory as b5

OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/character.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dynkin_from_doubled(weight):
    if any(weight[i] < weight[i + 1] for i in range(4)) or weight[4] < 0:
        return None
    differences = [weight[i] - weight[i + 1] for i in range(4)]
    if any(value % 2 for value in differences):
        return None
    return "".join(str(value // 2) for value in differences) + str(weight[4])


def main():
    # Lambda4(V) has doubled orthogonal highest weight (2,2,2,2,0).
    # The 32-dimensional spinor is minuscule with all +/-1 doubled weights.
    highest = (2, 2, 2, 2, 0)
    labels = []
    for signs in itertools.product((-1, 1), repeat=5):
        label = dynkin_from_doubled(tuple(a + b for a, b in zip(highest, signs)))
        if label is not None:
            labels.append(label)
    assert sorted(labels) == sorted(["00001", "10001", "01001", "00101", "00011"])
    dimensions = {label: b5.b5_dimension(label) for label in labels}
    assert dimensions == {"00001": 32, "10001": 320, "01001": 1408,
                          "00101": 3520, "00011": 5280}
    assert sum(dimensions.values()) == 32 * 330
    report = {
        "schema": "direct-splitting-fourform330-d1-character-v1",
        "passed": True,
        "spinor_tensor_fourform": dimensions,
        "multiplicities": {label: 1 for label in labels},
        "smallest_target": "00001",
        "smallest_target_map": "T(A)_alpha = Gamma^{abcd}_{alpha beta} D_beta A_abcd, up to scalar",
        "descent": "{D,Q}=0 implies TQ=-QT; ker T is Q-stable",
        "generic_support": "A single 32-valued superfield equation on 330 source superfields has a nonzero generic kernel, unlike the one-scalar-source first-D theorem.",
        "lowtype_source_columns": {"scalar_K36_N2": 2, "incoming_K16_N2": 2},
        "binding": {str((ROOT / 'src/eleven_dimensional_prepotential.rs').relative_to(ROOT)):
                    sha(ROOT / 'src/eleven_dimensional_prepotential.rs')},
        "boundary": "Character and type contract only. No source-constraint residual, scalar Fhat image in ker T, incoming odd16 rank, or off-shell closure is computed.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT), "irreps": dimensions}))


if __name__ == "__main__":
    main()
