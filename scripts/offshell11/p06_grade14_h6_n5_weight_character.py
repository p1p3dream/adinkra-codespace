#!/usr/bin/env python3
"""Separate combinatorial N5 raw type-768 weight count."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
OUT = P06 / "actual-image-selector-grade14-h6-n5-weight-character.json"


def add(*weights):
    return tuple(sum(w[j] for w in weights) for j in range(4))


def main():
    vector = [(2, 0, 0, 0), (0, 2, 0, 0), (0, 0, 2, 0), (0, 0, 0, 2),
              (0, 0, 0, 0), (0, 0, 0, -2), (0, 0, -2, 0), (0, -2, 0, 0), (-2, 0, 0, 0)]
    spinor = [tuple(1 if ((i >> (3 - j)) & 1) == 0 else -1 for j in range(4))
              for i in range(16)]
    shapes = {
        "44": [add(*(vector[i] for i in t)) for t in itertools.combinations_with_replacement(range(9), 2)],
        "84": [add(*(vector[i] for i in t)) for t in itertools.combinations(range(9), 3)],
        "128": [add(vector[i], spinor[j]) for i, j in itertools.product(range(9), range(16))],
    }
    radial = Counter(add(*(spinor[i] for i in t)) for t in itertools.combinations(range(16), 5))
    target = (3, 3, 3, 1)
    sectors = []
    for left, right in (("44", "44"), ("44", "84"), ("84", "44"),
                        ("84", "84"), ("128", "128")):
        pair = Counter(add(x, y) for x in shapes[left] for y in shapes[right])
        count = sum(multiplicity * radial.get(tuple(target[j] - weight[j] for j in range(4)), 0)
                    for weight, multiplicity in pair.items())
        sectors.append({"sector": f"{left}x{right}", "raw_target_weight_columns": count})
    assert [x["raw_target_weight_columns"] for x in sectors] == [9560, 18681, 18681, 35808, 103949]
    receipt = {"schema": "p06-grade14-h6-n5-weight-character-v1", "passed": True,
               "target_doubled_weight": list(target), "radial_degree": 5,
               "radial_word_count": sum(radial.values()), "radial_distinct_weights": len(radial),
               "raw_shape_dimensions": {kind: len(values) for kind, values in shapes.items()},
               "sectors": sectors, "total_raw_target_weight_columns": sum(x["raw_target_weight_columns"] for x in sectors),
               "scope": "Independent combinatorial count of complete raw weight columns for the parity-allowed ambient N5 tensor sectors, before trace/gamma projections or C_sigma. It is a count only, not a correction-image calculation."}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(hashlib.sha256(OUT.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
