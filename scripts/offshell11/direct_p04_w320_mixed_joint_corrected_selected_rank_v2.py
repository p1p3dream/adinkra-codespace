#!/usr/bin/env python3
"""Replay the corrected 35-row selected W320 system without a false RHS pivot."""

import hashlib
import json
import mmap
import struct
from fractions import Fraction
from pathlib import Path

import direct_p04_w320_mixed_joint_raw87_separator_v1 as old
from direct_p04_w320_mixed_constant_source_basis_v1 import LABELS
from direct_splitting_p04_w320_projected_gauge_rank_search import (
    insert_mod, projected, source_labels,
)

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
PREFLIGHT = BASE / "w320_mixed_joint_selected_gauge_preflight_31744_v2.json"
OUT = BASE / "w320_mixed_joint_corrected_selected_rank_v2.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    preflight = json.loads(PREFLIGHT.read_text())
    solution = json.loads(old.SOLUTION.read_text())
    assert preflight["passed"] and solution["passed"]
    labels = source_labels()
    assert len(labels) == 69 and len(LABELS) == 9
    layout = json.loads(old.LAYOUT.read_text())["formats"]["QGAUGEP1"]
    source = ROOT / layout["path"]
    assert sha(source) == layout["sha256"]
    offset = next(item["offset"] for item in layout["arrays"] if item["name"] == "BF")
    with source.open("rb") as stream, mmap.mmap(
            stream.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        bf = [struct.unpack_from("<i", raw, offset + 4 * ((0 * 231 + 175) * 352 + i))[0]
              for i in range(352)]
    bf_nonzero = [(i, v) for i, v in enumerate(bf) if v]
    functional_nonzero = []
    for i in range(352):
        unit = [0] * 352
        unit[i] = 1
        value = sum(v * projected(unit)[j] for j, v in bf_nonzero)
        if value:
            functional_nonzero.append((i, value))
    coefficients = {
        item["irrep"]: [[int(Fraction(value) * old.DEN) for value in row]
                         for row in item["coefficient_matrix"]]
        for item in solution["per_irrep"]
    }
    rows = [(f"seed:{i}", item["row"]) for i, item in enumerate(preflight["pivot_rows"])]
    for name, copy, j, charge, _ in old.REVERSE:
        rows.append((f"reverse:{name}:{copy}:{j}:{charge}",
                     old.reverse_row(name, copy, j, charge, labels, coefficients,
                                     bf_nonzero, functional_nonzero)))
    source_basis, augmented_basis, exact_basis = {}, {}, {}
    source_dependences = []
    for key, row in rows:
        source_pivot = insert_mod(source_basis, row[:87])
        augmented_pivot = insert_mod(augmented_basis, row)
        exact_status, _, exact_rhs = old.exact_insert(exact_basis, row, key)
        assert exact_status != "contradiction", (key, exact_rhs)
        if source_pivot is None:
            source_dependences.append(key)
            assert exact_status == "dependent" and exact_rhs == 0, key
        else:
            assert isinstance(exact_status, int), key
        if source_pivot is None:
            assert augmented_pivot is None, key
    assert len(source_basis) == len(augmented_basis) == len(exact_basis) == 34
    result = {
        "schema": "direct-p04-w320-mixed-joint-corrected-selected-rank-v2",
        "passed": True,
        "selected_rows": len(rows),
        "source_rank_mod_prime": len(source_basis),
        "augmented_rank_mod_prime": len(augmented_basis),
        "source_and_augmented_rank_exact": len(exact_basis),
        "prime": 1000000007,
        "source_dependences": source_dependences,
        "selected_row_descriptors": [key for key, _ in rows],
        "input_sha256": {
            str(path.relative_to(ROOT)): sha(path)
            for path in (PREFLIGHT, old.SOLUTION, old.LAYOUT, source,
                         Path(old.__file__), Path(__file__))
        },
        "scope": "Exact and one-prime rank replay of corrected 35 selected rows. Equal source and augmented rank means this finite selected system has no contradiction; it does not establish a solution of all gauge/reverse equations.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), len(rows), len(source_basis), len(augmented_basis), source_dependences)


if __name__ == "__main__":
    main()
