#!/usr/bin/env python3
"""Independent simple-root closure of the grade-eight N0 type768 source module."""

from collections import defaultdict, deque
import hashlib
import json
import math
from pathlib import Path

import p06_grade24_h3_type768_highest_gate as spin
from p06_grade8_h1_n0_type768_literal_independent_v1 import add_sparse_modular


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
SOURCE = P06 / "actual-image-selector-n0-total768-highest-physical-sources.json"
MODULE = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-n0-type768-target-weight-module-v2.json"
OUT = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-n0-module-lowering-independent-v1.json"
WANTED = (-1, -1, -1, 1)
PRIME = 1000003


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


SPIN_LOWER = [{spin.spin_raise(index, root): index for index in range(16)
               if spin.spin_raise(index, root) is not None} for root in range(4)]


def vector_step(index, root):
    label = spin.V[index]
    if root < 3:
        axis = root + 1
        if label == axis:
            return spin.V.index(axis + 1), 1
        if label == -(axis + 1):
            return spin.V.index(-axis), -1
    elif label == 4:
        return spin.V.index(0), 1
    elif label == 0:
        return spin.V.index(-4), -2
    return None


def parity(axes):
    return -1 if sum(axes[i] > axes[j] for i in range(len(axes))
                     for j in range(i + 1, len(axes))) & 1 else 1


def lower(state, root):
    answer = defaultdict(int)
    for (triple, vector, spinor), coefficient in state.items():
        for slot in range(3):
            moved = vector_step(triple[slot], root)
            if moved:
                axes = list(triple)
                axes[slot] = moved[0]
                if len(set(axes)) == 3:
                    answer[tuple(sorted(axes)), vector, spinor] += coefficient * moved[1] * parity(axes)
        moved = vector_step(vector, root)
        if moved:
            answer[triple, moved[0], spinor] += coefficient * moved[1]
        moved_spinor = SPIN_LOWER[root].get(spinor)
        if moved_spinor is not None:
            answer[triple, vector, moved_spinor] += coefficient
    return {key: value for key, value in answer.items() if value}


def weight(state):
    triple, vector, spinor = next(iter(state))
    return tuple(sum(spin.vw(index)[axis] for index in triple) +
                 spin.vw(vector)[axis] + spin.sw(spinor)[axis]
                 for axis in range(4))


def main():
    assert not OUT.exists()
    source, producer = [json.loads(path.read_text()) for path in (SOURCE, MODULE)]
    assert source["passed"] and producer["passed"]
    seed = {(tuple(triple), vector, spinor): coefficient
            for triple, vector, spinor, coefficient in source["entries"][0]["highest_seed"]}
    assert weight(seed) == (3, 3, 3, 1)
    echelon = defaultdict(dict)
    assert add_sparse_modular(seed, echelon[weight(seed)], PRIME)
    queue = deque([seed])
    by_weight = defaultdict(list)
    by_weight[weight(seed)].append(seed)
    while queue:
        state = queue.popleft()
        for root in range(4):
            child = lower(state, root)
            if not child:
                continue
            divisor = math.gcd(*child.values())
            child = {key: value // divisor for key, value in child.items()}
            key = weight(child)
            if add_sparse_modular(child, echelon[key], PRIME):
                by_weight[key].append(child)
                queue.append(child)
    assert sum(map(len, by_weight.values())) == 768
    assert len(by_weight[WANTED]) == 12
    producer_echelon = {}
    for records in producer["target_weight_states"]:
        state = {(tuple(record[:3]), record[3], record[4]): record[5]
                 for record in records}
        assert weight(state) == WANTED
        assert add_sparse_modular(state, producer_echelon, PRIME)
    assert len(producer_echelon) == 12
    # No producer target vector may enlarge the independently generated weight space.
    for state in producer_echelon.values():
        assert not add_sparse_modular(state, echelon[WANTED], PRIME)
    assert {"/".join(map(str, key)): len(value) for key, value in sorted(by_weight.items())} == producer["weight_multiplicities"]
    receipt = {
        "schema": "p06-grade8-q6-theta20-40010-h1-n0-module-lowering-independent-v1",
        "passed": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (SOURCE, MODULE)},
        "modular_prime": PRIME,
        "independent_full_module_dimension": 768,
        "independent_target_weight_multiplicity": 12,
        "all_weight_multiplicities_equal_producer": True,
        "producer_target_twelve_span_independent_weight_space": True,
        "scope": "Independent simple-root closure and modular rank of the abstract type768 source from the sealed highest seed. The target-weight slice has dimension12 and matches the producer slice. Physical map, correction target and selector are separate.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT), flush=True)


if __name__ == "__main__":
    main()
