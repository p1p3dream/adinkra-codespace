#!/usr/bin/env python3
"""Independent Spin9 weight-count preflight for grade16 h7 corrections."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter
from pathlib import Path

import p06_grade24_h3_type768_highest_gate as spin

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade16-h7-n6-weight-independent-audit.json"
TARGET = (3, 3, 3, 1)
SECTORS = (("44", "128"), ("84", "128"), ("128", "44"), ("128", "84"))


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def add(*weights):
    return tuple(sum(w[i] for w in weights) for i in range(4))


def neg_sub(total, first, second):
    return tuple(total[i] - first[i] - second[i] for i in range(4))


def shape_weights(kind: str) -> Counter:
    if kind == "44":
        shapes = itertools.combinations_with_replacement(range(9), 2)
        return Counter(add(spin.vw(a), spin.vw(b)) for a, b in shapes)
    if kind == "84":
        shapes = itertools.combinations(range(9), 3)
        return Counter(add(*(spin.vw(v) for v in triple)) for triple in shapes)
    assert kind == "128"
    return Counter(add(spin.vw(v), spin.sw(s))
                   for v, s in itertools.product(range(9), range(16)))


def main() -> None:
    shape = {kind: shape_weights(kind) for kind in ("44", "84", "128")}
    assert {kind: sum(count.values()) for kind, count in shape.items()} == {
        "44": 45, "84": 84, "128": 144}
    level_counts = {}
    radial_weights = {}
    for degree in (0, 2, 4, 6):
        radial = Counter(add(*(spin.sw(s) for s in subset))
                         for subset in itertools.combinations(range(16), degree))
        radial_weights[str(degree)] = len(radial)
        counts = []
        for left, right in SECTORS:
            counts.append(sum(left_multiplicity * right_multiplicity
                              * radial[neg_sub(TARGET, left_weight, right_weight)]
                              for left_weight, left_multiplicity in shape[left].items()
                              for right_weight, right_multiplicity in shape[right].items()))
        level_counts[str(degree)] = counts
    assert level_counts["0"] == [3, 11, 3, 11]
    assert level_counts["2"] == [836, 1733, 836, 1733]
    assert level_counts["4"] == [13286, 25932, 13286, 25932]
    assert level_counts["6"] == [57415, 110271, 57415, 110271]
    assert sum(level_counts["6"]) == 335372
    receipt = {
        "schema": "p06-grade16-h7-n6-weight-independent-audit-v1",
        "passed": True,
        "target_doubled_spin9_weight": list(TARGET),
        "ordered_sectors": [f"{a}x{b}" for a, b in SECTORS],
        "raw_target_weight_columns_by_radial_degree": level_counts,
        "distinct_radial_weights_by_degree": radial_weights,
        "n6_total_raw_columns_per_selected_row": 335372,
        "scope": "Exact raw tensor weight-space count before physical trace constraints. It sizes the ambient N6 h6 correction search at grade16 h7; no Fhat row, C_sigma lattice, or selector inference is made.",
        "input_sha256": {
            str(Path(spin.__file__).relative_to(ROOT)): sha(Path(spin.__file__))},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), level_counts["6"])


if __name__ == "__main__":
    main()
