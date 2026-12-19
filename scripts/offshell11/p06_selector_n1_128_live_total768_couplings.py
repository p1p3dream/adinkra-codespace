#!/usr/bin/env python3
"""Couple the two C-admissible N1 left irreps to right128 total type768."""
from __future__ import annotations

import hashlib
import json
import math
from collections import defaultdict, deque
from pathlib import Path

import p06_grade24_h3_type768_highest_gate as spin
from p06_selector_n1_128_right128_total768_highest import exact_kernel, add

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
LEFT = BASE / "actual-image-selector-n1-128-abstract-highest.json"
SCREEN = BASE / "actual-image-selector-n1-128-source-membership.json"
FULL = BASE / "actual-image-selector-n1-128-right128-total768-highest.json"
PHASE = BASE / "actual-image-curvature-fourform-grade24-h3-type768-highest.json"
OUT = BASE / "actual-image-selector-n1-128-live-total768-couplings.json"
TARGET = (3, 3, 3, 1)
MODULUS = 2147483647


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


SPIN_LOWER = [{spin.spin_raise(index, root): index for index in range(16)
               if spin.spin_raise(index, root) is not None} for root in range(4)]


def vector_lower(index, root):
    value = spin.V[index]
    if root < 3:
        axis = root + 1
        if value == axis:
            return spin.V.index(axis + 1), 1
        if value == -(axis + 1):
            return spin.V.index(-axis), -1
    elif value == 4:
        return spin.V.index(0), 1
    elif value == 0:
        return spin.V.index(-4), -2
    return None


def left_lower(source, root):
    result = defaultdict(int)
    for (vector, physical, radical), value in source.items():
        next_vector = vector_lower(vector, root)
        if next_vector:
            result[(next_vector[0], physical, radical)] += value * next_vector[1]
        next_physical = SPIN_LOWER[root].get(physical)
        if next_physical is not None:
            result[(vector, next_physical, radical)] += value
        next_radical = SPIN_LOWER[root].get(radical)
        if next_radical is not None:
            result[(vector, physical, next_radical)] += value
    return {key: value for key, value in result.items() if value}


def weight_left(source):
    vector, physical, radical = next(iter(source))
    return tuple(spin.vw(vector)[i] + spin.sw(physical)[i] + spin.sw(radical)[i]
                 for i in range(4))


def add_modular(source, echelon):
    row = {key: value % MODULUS for key, value in source.items() if value % MODULUS}
    while row:
        lead = min(row)
        old = echelon.get(lead)
        if old is None:
            inverse = pow(row[lead], -1, MODULUS)
            echelon[lead] = {key: value * inverse % MODULUS for key, value in row.items()}
            return True
        scale = row.pop(lead)
        for key, value in old.items():
            if key == lead:
                continue
            next_value = (row.get(key, 0) - scale * value) % MODULUS
            if next_value:
                row[key] = next_value
            else:
                row.pop(key, None)
    return False


def left_module(seed):
    queue = deque([seed])
    by_weight = defaultdict(list)
    by_weight[weight_left(seed)].append(seed)
    echelon = defaultdict(dict)
    add_modular(seed, echelon[weight_left(seed)])
    while queue:
        source = queue.popleft()
        for root in range(4):
            next_source = left_lower(source, root)
            if not next_source:
                continue
            divisor = math.gcd(*next_source.values())
            next_source = {key: value // divisor for key, value in next_source.items()}
            weight = weight_left(next_source)
            if add_modular(next_source, echelon[weight]):
                by_weight[weight].append(next_source)
                queue.append(next_source)
    return by_weight


def right_bases(gamma, phases):
    by_weight = defaultdict(list)
    for vector in range(9):
        for spinor in range(16):
            weight = tuple(spin.vw(vector)[i] + spin.sw(spinor)[i] for i in range(4))
            by_weight[weight].append((vector, spinor))
    bases = {}
    for weight, columns in by_weight.items():
        rows = defaultdict(dict)
        for column, (vector, spinor) in enumerate(columns):
            for output in range(16):
                add(rows, output, column,
                    gamma[spin.PHYSICAL_GAMMA_INDEX[vector]][output][spinor]
                    * phases[spinor] * phases[output])
        _, kernel = exact_kernel(rows, len(columns))
        bases[weight] = [{columns[index]: value for index, value in enumerate(vector) if value}
                         for vector in kernel]
    assert sum(map(len, bases.values())) == 128
    return bases


def raise_state(source, root):
    result = defaultdict(int)
    for (v, a, r, u, b), value in source.items():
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
            result[tuple(indices)] += value * coefficient
    return {key: value for key, value in result.items() if value}


def couple(left, right):
    result = defaultdict(int)
    for l, x in left.items():
        for r, y in right.items():
            result[(*l, *r)] += x * y
    return {key: value for key, value in result.items() if value}


def main():
    left = json.loads(LEFT.read_text())
    full = json.loads(FULL.read_text())
    screen = json.loads(SCREEN.read_text())
    assert left["passed"] and full["passed"] and screen["passed"]
    gamma = spin.read_gamma()
    phases = json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    right = right_bases(gamma, phases)
    outputs = []
    for highest, dimension in (((4, 2, 0, 0), 231), ((2, 2, 0, 0), 36)):
        entry = next(item for item in left["entries"] if item["doubled_highest"] == list(highest))
        seed = {tuple(record[:3]): record[3] for record in entry["seed"]}
        module = left_module(seed)
        assert sum(map(len, module.values())) == dimension
        columns = []
        for weight, left_states in module.items():
            required = tuple(TARGET[i] - weight[i] for i in range(4))
            for l in left_states:
                for r in right.get(required, []):
                    columns.append(couple(l, r))
        rows = defaultdict(dict)
        for column, source in enumerate(columns):
            for root in range(4):
                for key, value in raise_state(source, root).items():
                    add(rows, (root, key), column, value)
        rank, kernel = exact_kernel(rows, len(columns))
        assert rank == len(columns) - 1 and len(kernel) == 1
        total = defaultdict(int)
        for coefficient, source in zip(kernel[0], columns):
            for key, value in source.items():
                total[key] += coefficient * value
        total = {key: value for key, value in total.items() if value}
        assert total and all(not raise_state(total, root) for root in range(4))
        divisor = math.gcd(*total.values())
        total = {key: value // divisor for key, value in total.items()}
        outputs.append({"left_highest": list(highest), "left_dimension": dimension,
                        "left_module_weights": len(module), "coupling_weight_columns": len(columns),
                        "raising_rows": len(rows), "raising_rank": rank,
                        "highest_support": len(total),
                        "highest_seed": [[*key, value] for key, value in sorted(total.items())]})
    receipt = {
        "schema": "p06-selector-n1-128-live-total768-couplings-v1",
        "passed": True,
        "target_doubled_highest": list(TARGET),
        "right128_weight_basis_dimension": sum(map(len, right.values())),
        "entries": outputs,
        "scope": "Exact abstract total-type768 highest couplings from the two native C_sigma-surviving physical128 left irreps 231 and 36 to right physical128. Left modules generated by exact Chevalley lowering and dimension checks; right gamma trace exact. Physical coordinate adapter, right Morita C_F J^-1 variance, unit Fhat and selector remain open.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (LEFT, SCREEN, FULL, PHASE, spin.GAMMA)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), [(item["left_dimension"], item["coupling_weight_columns"],
                      item["highest_support"]) for item in outputs])


if __name__ == "__main__":
    main()
