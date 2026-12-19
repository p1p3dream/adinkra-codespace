#!/usr/bin/env python3
"""Exact highest vectors for each multiplicity-free radical exterior irrep."""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_type768_highest_gate as spin
from p06_selector_n1_128_right128_total768_highest import exact_kernel, add
from direct_splitting_fourform330_d1_320_theta6_highest import sign

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
FACTOR = BASE / "coupled_vector_320_morita_factorized_scalar_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def solve(degree: int, highest: tuple[int, int, int, int]) -> dict:
    columns = [indices for indices in itertools.combinations(range(16), degree)
               if tuple(sum(spin.sw(i)[a] for i in indices) for a in range(4)) == highest]
    rows = defaultdict(dict)
    for column, indices in enumerate(columns):
        for root in range(4):
            for slot, old in enumerate(indices):
                moved = spin.spin_raise(old, root)
                if moved is None:
                    continue
                changed = indices[:slot] + (moved,) + indices[slot + 1:]
                orientation = sign(changed)
                if orientation:
                    add(rows, (root, tuple(sorted(changed))), column, orientation)
    rank, basis = exact_kernel(rows, len(columns))
    assert len(basis) == 1
    vector = basis[0]
    assert all(sum(value * vector[column] for column, value in row.items()) == 0
               for row in rows.values())
    mutation_detected = False
    for column in range(len(columns)):
        if any(row.get(column, 0) for row in rows.values()):
            mutated = vector.copy()
            mutated[column] += 1
            mutation_detected = any(sum(value * mutated[j] for j, value in row.items())
                                    for row in rows.values())
            break
    return {
        "highest_weight": list(highest),
        "weight_columns": len(columns),
        "raising_rows": len(rows),
        "raising_rank": rank,
        "highest_multiplicity": len(basis),
        "basis_support": [[list(indices), value] for indices, value in zip(columns, vector) if value],
        "mutation_detected": mutation_detected,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("degree", type=int, choices=range(17))
    args = parser.parse_args()
    degree = args.degree
    out = BASE / f"coupled_vector_320_radical_highest_k{degree}_v1.json"
    assert not out.exists()
    factor = json.loads(FACTOR.read_text())
    assert factor["passed"] and factor["radical_multiplicity_free_all_degrees"]
    expected = factor["by_radical_degree"][degree]["radical_irreps"]
    assert all(row[4] == 1 for row in expected)
    records = [solve(degree, tuple(row[:4])) for row in expected]
    assert all(record["highest_multiplicity"] == 1 for record in records)
    if 2 <= degree <= 14:
        assert any(record["mutation_detected"] for record in records)
    report = {
        "schema": "coupled-vector-320-radical-highest-v1",
        "passed": True,
        "radical_degree": degree,
        "irreps": records,
        "irrep_count": len(records),
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (FACTOR, Path(spin.__file__),
                                      Path(exact_kernel.__code__.co_filename).resolve(),
                                      Path(sign.__code__.co_filename).resolve(), Path(__file__))},
        "boundary": "Exact abstract radical exterior highest vectors only. No external-physical highest vectors, invariant pairings, coupled operator entries, or integral Smith result.",
    }
    out.write_text(json.dumps(report, sort_keys=True, indent=2) + "\n")
    print(json.dumps({"receipt": str(out.relative_to(ROOT)), "sha256": sha(out),
                      "degree": degree, "irreps": len(records),
                      "max_weight_columns": max(record["weight_columns"] for record in records),
                      "max_basis_support": max(len(record["basis_support"]) for record in records)}))


if __name__ == "__main__":
    main()
