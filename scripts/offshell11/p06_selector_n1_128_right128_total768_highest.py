#!/usr/bin/env python3
"""Exact total Spin9 type768 highest basis in 128 x 16 x 128 at N1."""
from __future__ import annotations

import hashlib
import json
import math
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import p06_grade24_h3_type768_highest_gate as spin

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-selector-n1-128-right128-total768-highest.json"
TARGET = (3, 3, 3, 1)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def add(rows, label, column, coefficient):
    if coefficient:
        rows[label][column] = rows[label].get(column, 0) + int(coefficient)


def exact_kernel(rows, width):
    pivots = {}
    for raw in rows.values():
        row = {column: Fraction(value) for column, value in raw.items() if value}
        while row:
            lead = min(row)
            old = pivots.get(lead)
            if old is None:
                scale = row[lead]
                pivots[lead] = {column: value / scale for column, value in row.items()}
                break
            scale = row.pop(lead)
            for column, value in old.items():
                if column == lead:
                    continue
                next_value = row.get(column, Fraction(0)) - scale * value
                if next_value:
                    row[column] = next_value
                else:
                    row.pop(column, None)
    free = [column for column in range(width) if column not in pivots]
    vectors = []
    for chosen in free:
        vector = [Fraction(0)] * width
        vector[chosen] = 1
        for lead in sorted(pivots, reverse=True):
            vector[lead] = -sum(value * vector[column]
                                for column, value in pivots[lead].items()
                                if column != lead)
        denominator = math.lcm(*(value.denominator for value in vector))
        integer = [int(value * denominator) for value in vector]
        divisor = math.gcd(*integer)
        vectors.append([value // divisor for value in integer])
    return len(pivots), vectors


def main():
    gamma = spin.read_gamma()
    phase_path = BASE / "actual-image-curvature-fourform-grade24-h3-type768-highest.json"
    phases = json.loads(phase_path.read_text())["abstract_spinor_phase_from_physical"]
    columns = [(v, a, r, u, b)
               for v in range(9) for a in range(16) for r in range(16)
               for u in range(9) for b in range(16)
               if tuple(spin.vw(v)[i] + spin.sw(a)[i] + spin.sw(r)[i] +
                        spin.vw(u)[i] + spin.sw(b)[i] for i in range(4)) == TARGET]
    assert len(columns) == 351
    rows = defaultdict(dict)
    for column, (v, a, r, u, b) in enumerate(columns):
        for root in range(4):
            for slot, index, action in ((0, v, spin.vector_raise),
                                        (1, a, spin.spin_raise),
                                        (2, r, spin.spin_raise),
                                        (3, u, spin.vector_raise),
                                        (4, b, spin.spin_raise)):
                moved = action(index, root)
                if moved is None:
                    continue
                next_index, coefficient = moved if slot in (0, 3) else (moved, 1)
                indices = [v, a, r, u, b]
                indices[slot] = next_index
                add(rows, ("raise", root, *indices), column, coefficient)
        for output in range(16):
            first = gamma[spin.PHYSICAL_GAMMA_INDEX[v]][output][a]
            second = gamma[spin.PHYSICAL_GAMMA_INDEX[u]][output][b]
            add(rows, ("left_gamma", output, r, u, b), column,
                first * phases[a] * phases[output])
            add(rows, ("right_gamma", v, a, r, output), column,
                second * phases[b] * phases[output])
    assert len(rows) == 574
    rank, vectors = exact_kernel(rows, len(columns))
    assert rank == 341 and len(vectors) == 10
    for vector in vectors:
        assert all(sum(value * vector[column] for column, value in row.items()) == 0
                   for row in rows.values())
    seeds = [[[list(columns[column]), value] for column, value in enumerate(vector) if value]
             for vector in vectors]
    receipt = {
        "schema": "p06-selector-n1-128-right128-total768-highest-v1",
        "passed": True,
        "target_doubled_highest": list(TARGET),
        "weight_columns": len(columns),
        "raising_and_two_gamma_trace_rows": len(rows),
        "nonzero_matrix_entries": sum(len(row) for row in rows.values()),
        "exact_rank": rank,
        "highest_multiplicity": len(vectors),
        "seed_supports": [len(seed) for seed in seeds],
        "seeds": seeds,
        "scope": "Complete abstract total-type768 highest basis in physical128 tensor radical16 tensor right physical128, with both vector-spinor gamma traces. It does not yet impose native C_sigma, right Morita variance, unit Fhat or selector.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (phase_path, spin.GAMMA, Path(spin.__file__))},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), receipt["seed_supports"])


if __name__ == "__main__":
    main()
