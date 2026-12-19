#!/usr/bin/env python3
"""Two total type768 highest lines in physical44 tensor radial16 tensor right84."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import p06_grade18_h3_type768_highest as action
import p06_grade24_h3_type768_physical_source as physical

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
CHARACTER = P06 / "actual-image-selector-three-factor-morita-character-audit.json"
OUT = P06 / "actual-image-selector-n1-44-right84-total768-highest.json"
TARGET = (3, 3, 3, 1)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def weight(key):
    pair, spinor, triple = key
    return tuple(sum(action.vw(v)[i] for v in pair)
                 + action.sw(spinor)[i]
                 + sum(action.vw(v)[i] for v in triple)
                 for i in range(4))


def raise_one(key, simple):
    pair, spinor, triple = key
    out = defaultdict(int)
    for slot, vector in enumerate(pair):
        moved = action.vector_raise(vector, simple)
        if moved is not None:
            changed = list(pair)
            changed[slot] = moved[0]
            out[(tuple(sorted(changed)), spinor, triple)] += moved[1]
    moved = action.spin_raise(spinor, simple)
    if moved is not None:
        out[(pair, moved, triple)] += 1
    for slot, vector in enumerate(triple):
        moved = action.vector_raise(vector, simple)
        if moved is not None:
            changed = list(triple)
            changed[slot] = moved[0]
            if len(set(changed)) == 3:
                out[(pair, spinor, tuple(sorted(changed)))] += (
                    moved[1] * action.inversion_sign(changed))
    return {key: value for key, value in out.items() if value}


def metric_trace(pair):
    trace = 0j
    for left, a in physical.vector_numerators(pair[0]):
        for right, b in physical.vector_numerators(pair[1]):
            if left == right:
                trace += 2 * a * b
    assert trace.imag == 0 and trace.real == int(trace.real)
    return int(trace.real)


def main() -> None:
    character = json.loads(CHARACTER.read_text())
    assert character["passed"]
    assert character["levels"]["1"]["44"]["total_type768_by_right_spectator"]["84"] == 2
    columns = [(pair, spinor, triple)
               for pair in itertools.combinations_with_replacement(range(9), 2)
               for spinor in range(16)
               for triple in itertools.combinations(range(9), 3)
               if weight((pair, spinor, triple)) == TARGET]
    assert len(columns) == 63
    blocks = [[raise_one(column, simple) for column in columns] for simple in range(4)]
    rows = []
    row_count = []
    for block in blocks:
        labels = sorted(set().union(*(set(column) for column in block)))
        row_count.append(len(labels))
        rows.extend([[column.get(label, 0) for column in block] for label in labels])
    trace_labels = sorted({(spinor, triple) for pair, spinor, triple in columns
                           if metric_trace(pair)})
    rows.extend([[metric_trace(pair) if (spinor, triple) == label else 0
                  for pair, spinor, triple in columns] for label in trace_labels])
    rank, nullspace = action.rref_nullspace(rows, len(columns))
    assert rank == 61 and len(nullspace) == 2
    highest = []
    for vector in nullspace:
        seed = [(columns[i], coefficient)
                for i, coefficient in enumerate(vector) if coefficient]
        for block in blocks:
            for label in set().union(*(set(column) for column in block)):
                assert sum(vector[i] * column.get(label, 0)
                           for i, column in enumerate(block)) == 0
        highest.append([{"metric_pair": list(key[0]), "radical_spinor": key[1],
                         "right_threeform": list(key[2]), "coefficient": coefficient}
                        for key, coefficient in seed])
    mutated = list(nullspace[0])
    mutated[0] += 1
    assert any(sum(mutated[i] * column.get(label, 0)
                   for i, column in enumerate(block)) != 0
               for block in blocks
               for label in set().union(*(set(column) for column in block)))
    receipt = {
        "schema": "p06-selector-n1-44-right84-total768-highest-v1",
        "passed": True,
        "target_doubled_highest": list(TARGET),
        "weight_columns": len(columns),
        "raising_rows_by_root": row_count,
        "metric_trace_rows": len(trace_labels),
        "raising_rank": rank,
        "highest_multiplicity": len(nullspace),
        "highest_seeds": highest,
        "raising_mutation_detected": True,
        "scope": "Complete two-line abstract total Spin9 type768 highest basis in physical44 tensor radial16 tensor right84 at N1. It does not yet project out the left128 line, establish C_sigma membership, or test a unit-Fock selector row.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (CHARACTER, Path(action.__file__))},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT), [len(seed) for seed in highest])


if __name__ == "__main__":
    main()
