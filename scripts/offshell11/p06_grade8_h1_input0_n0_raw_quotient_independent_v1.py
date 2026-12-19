#!/usr/bin/env python3
"""Independent full-row-rank check for the broad grade-eight N0 raw tensor sector."""

from collections import defaultdict
import hashlib
import json
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
import p06_selector_n1_128_live_total768_unit_rows as inverse_api
import p06_selector_split_to_unit_fock_adapter as rotor_api
import p06_selector_split_to_unit_physical_adapter_audit as physical
import vector_grade14_transverse_scalar_coordinate_charge_dual as join_api


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
PRODUCER = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-input0-n0-raw-quotient-preflight-v1.json"
TARGET = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-input0-full-output-v1.json"
OUT = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-input0-n0-raw-quotient-independent-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def mul(a, b):
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def rank_and_witness(columns, prime):
    # Maintain a true reduced column basis. Unlike append-order echelon, every
    # new pivot is removed from all old vectors, so pivot order cannot matter.
    basis = {}
    witness = []
    for label, column in columns:
        row = [x % prime for x in column]
        for pivot in sorted(basis):
            factor = row[pivot]
            if factor:
                previous = basis[pivot]
                row = [(x - factor * y) % prime for x, y in zip(row, previous)]
        pivot = next((i for i, value in enumerate(row) if value), None)
        if pivot is None:
            continue
        scale = pow(row[pivot], -1, prime)
        row = [x * scale % prime for x in row]
        for old_pivot, old in list(basis.items()):
            factor = old[pivot]
            if factor:
                basis[old_pivot] = [(x - factor * y) % prime for x, y in zip(old, row)]
        basis[pivot] = row
        witness.append(label)
        if len(basis) == 72:
            break
    return len(basis), witness


def main():
    assert not OUT.exists()
    producer, target = [json.loads(path.read_text()) for path in (PRODUCER, TARGET)]
    assert producer["passed"] and target["passed"]
    outputs = producer["source_output_states"]
    assert len(outputs) == 36 and outputs == sorted(outputs)
    pbw = fock.load_pbw()
    inverse = {state: index for index, state in enumerate(pbw[0])}
    for state in outputs:
        index = inverse[state]
        reverse = []
        for source_index, source_state in enumerate(pbw[0]):
            step = index - pbw[1][source_index]
            if 0 <= step < pbw[2][source_index]:
                raw = pbw[4][pbw[3][source_index] + step]
                assert raw % 256 == 0
                factor = raw // 256 + (660 if source_index == index else 0)
                if factor:
                    reverse.append((source_state, factor))
        assert reverse == [(state, 660)]
    h = rotor_api.load_h()
    split = inverse_api.inverse_phys(0, h)
    assert len(split) == 256
    weighted = {(active, radical): int(weight * 65536)
                for (active, radical), weight in split.items()}
    assert all(weight * 65536 == weighted[key] for key, weight in split.items())
    _, join = join_api.read_join()
    physical_left = range(44, 256)
    right = {active: [(r, value) for r in physical_left
                      if (value := join[r].get(active ^ 255))]
             for active, _ in weighted}
    columns = defaultdict(lambda: [0] * 72)
    for j, state in enumerate(outputs):
        output_basis = {}
        for label in rotor_api.candidate_split_labels(state):
            value = physical.physical_basis(*label, h).get(state, 0)
            if value:
                output_basis[label] = 660 * value
        by_radical = defaultdict(list)
        for (active, radical), value in output_basis.items():
            for l in physical_left:
                z = join[l].get(active)
                if z:
                    by_radical[radical].append((l, mul((value, 0), z)))
        for (active, radical), weight in weighted.items():
            phase = -1 if (active & 0xaa).bit_count() % 2 else 1
            for l, left_value in by_radical.get(radical, ()):
                for r, right_value in right[active]:
                    if not ((44 <= l < 128 <= r < 256) or
                            (44 <= r < 128 <= l < 256)):
                        continue
                    re, im = mul(left_value, right_value)
                    vector = columns[l, r]
                    vector[j] += weight * phase * re
                    vector[36 + j] += weight * phase * im
    active = [(label, vector) for label, vector in sorted(columns.items()) if any(vector)]
    assert len(active) == producer["nonzero_raw_physical_tensor_columns"] == 2688
    complex_columns = active + [(("i",) + label,
                                 [-value for value in vector[36:]] + vector[:36])
                                for label, vector in active]
    ranks = {}
    for prime in (1000003, 1000033):
        rank, witness = rank_and_witness(complex_columns, prime)
        assert rank == producer["modular_ranks"][str(prime)]["ambient_raw_rank"] == 72
        assert len(witness) == 72
        ranks[str(prime)] = {"rank": rank,
                             "first_72_independent_physical_columns": [list(x) for x in witness]}
    result = {
        "schema": "p06-grade8-q6-theta20-40010-h1-input0-n0-raw-quotient-independent-v1",
        "passed": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (PRODUCER, TARGET, fock.PBW, join_api.JOIN, rotor_api.GAMMA)},
        "all_36_pbw_reverses_diagonal_660": True,
        "raw_nonzero_physical_tensor_columns": len(active),
        "complex_columns": len(complex_columns),
        "robust_rref_ranks": ranks,
        "scope": "The broad raw physical N0 84x128 plus128x84 tensor image saturates these 36 input0 source output coordinates over two primes. This does not establish membership in the narrower type768 ambient correction or a selector lift.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT), flush=True)


if __name__ == "__main__":
    main()
