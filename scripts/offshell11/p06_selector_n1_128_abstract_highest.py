#!/usr/bin/env python3
"""All eight exact Spin9 highest seeds in physical128 tensor radical16."""
from __future__ import annotations

import hashlib
import json
import math
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import p06_grade24_h3_type768_highest_gate as spin9

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PHASE = BASE / "actual-image-curvature-fourform-grade24-h3-type768-highest.json"
CHARACTER = BASE / "actual-image-selector-n1-complete-left-character.json"
OUT = BASE / "actual-image-selector-n1-128-abstract-highest.json"
WEIGHTS = [(4, 2, 2, 2), (4, 2, 2, 0), (4, 2, 0, 0), (4, 0, 0, 0),
           (2, 2, 2, 2), (2, 2, 2, 0), (2, 2, 0, 0), (2, 0, 0, 0)]


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank_kernel(rows: list[list[int]], width: int) -> tuple[int, list[list[int]]]:
    matrix = [[Fraction(value) for value in row] for row in rows]
    pivots = []
    rank = 0
    for col in range(width):
        pivot = next((row for row in range(rank, len(matrix)) if matrix[row][col]), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        scale = matrix[rank][col]
        matrix[rank] = [value / scale for value in matrix[rank]]
        for row in range(len(matrix)):
            if row != rank and matrix[row][col]:
                scale = matrix[row][col]
                matrix[row] = [matrix[row][i] - scale * matrix[rank][i]
                               for i in range(width)]
        pivots.append(col)
        rank += 1
    kernel = []
    for free in range(width):
        if free in pivots:
            continue
        vector = [Fraction(0)] * width
        vector[free] = Fraction(1)
        for row, col in enumerate(pivots):
            vector[col] = -matrix[row][free]
        denominator = math.lcm(*(value.denominator for value in vector))
        integer = [int(value * denominator) for value in vector]
        divisor = math.gcd(*integer)
        kernel.append([value // divisor for value in integer])
    return rank, kernel


def raise_column(column: tuple[int, int, int], root: int) -> dict[tuple[int, int, int], int]:
    vector, physical_spinor, radical_spinor = column
    output = defaultdict(int)
    moved = spin9.vector_raise(vector, root)
    if moved is not None:
        output[(moved[0], physical_spinor, radical_spinor)] += moved[1]
    moved = spin9.spin_raise(physical_spinor, root)
    if moved is not None:
        output[(vector, moved, radical_spinor)] += 1
    moved = spin9.spin_raise(radical_spinor, root)
    if moved is not None:
        output[(vector, physical_spinor, moved)] += 1
    return {key: value for key, value in output.items() if value}


def main() -> None:
    character = json.loads(CHARACTER.read_text())
    assert character["passed"]
    gamma = spin9.read_gamma()
    phases = json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    entries = []
    for target in WEIGHTS:
        columns = [(vector, physical_spinor, radical_spinor)
                   for vector in range(9) for physical_spinor in range(16)
                   for radical_spinor in range(16)
                   if tuple(spin9.vw(vector)[i] + spin9.sw(physical_spinor)[i]
                            + spin9.sw(radical_spinor)[i] for i in range(4)) == target]
        images = []
        for vector, physical_spinor, radical_spinor in columns:
            image = {}
            for root in range(4):
                for key, value in raise_column((vector, physical_spinor, radical_spinor), root).items():
                    image[(root, key)] = value
            for row in range(16):
                value = (gamma[spin9.PHYSICAL_GAMMA_INDEX[vector]][row][physical_spinor]
                         * phases[physical_spinor] * phases[row])
                if value:
                    image[(4, (row, radical_spinor))] = value
            images.append(image)
        keys = sorted(set().union(*(set(image) for image in images)))
        rows = [[image.get(key, 0) for image in images] for key in keys]
        rank, kernel = rank_kernel(rows, len(columns))
        assert rank == len(columns) - 1 and len(kernel) == 1
        seed = [(columns[i], value) for i, value in enumerate(kernel[0]) if value]
        assert len(seed) == len(columns)
        assert all(sum(value * image.get(key, 0)
                       for image, value in zip(images, kernel[0])) == 0 for key in keys)
        mutated = list(kernel[0])
        mutated[0] += 1
        assert any(sum(value * image.get(key, 0)
                       for image, value in zip(images, mutated)) != 0 for key in keys) if keys else True
        entries.append({"doubled_highest": list(target),
                        "weight_columns": len(columns), "raising_and_gamma_trace_rows": len(rows),
                        "exact_rank": rank, "highest_support": len(seed),
                        "max_abs_coefficient": max(abs(value) for _, value in seed),
                        "seed": [[*column, value] for column, value in seed],
                        "raising_and_trace_zero": True,
                        "mutation_detected": bool(keys)})
    assert [entry["weight_columns"] for entry in entries] == [1, 2, 4, 8, 9, 16, 28, 48]
    receipt = {
        "schema": "p06-selector-n1-128-abstract-highest-v1",
        "passed": True,
        "entries": entries,
        "scope": "Complete eight multiplicity-one abstract highest seeds in physical gamma-traceless vector-spinor128 tensor radical Spin9 spinor16. Exact four-root raising and physical gamma-trace kernels; no physical-coordinate adapter, C_sigma membership, Fhat image, or selector inference yet.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (PHASE, CHARACTER, spin9.GAMMA, Path(spin9.__file__))},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
