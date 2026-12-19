#!/usr/bin/env python3
"""Find an exact short PBW expression for the q=1 hook gauge-highest input."""

import json
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/11d-offshell-work/P06"
V = [1, 2, 3, 4, 5, 0, -5, -4, -3, -2, -1]
TRIPLES = list(combinations(range(11), 3))
TRI = {t: i for i, t in enumerate(TRIPLES)}
NEED = (1, 1, 2, 2, 2)


def vstep(i, root, direction):
    k = root + 1
    v = V[i]
    result = None
    if root < 4:
        if direction == 1:
            if v == k + 1:
                result = (k, 1)
            if v == -k:
                result = (-(k + 1), -1)
        else:
            if v == k:
                result = (k + 1, 1)
            if v == -(k + 1):
                result = (-k, -1)
    else:
        if direction == 1:
            if v == 0:
                result = (5, 2)
            if v == -5:
                result = (0, -1)
        else:
            if v == 5:
                result = (0, 1)
            if v == 0:
                result = (-5, -2)
    return None if result is None else (V.index(result[0]), result[1])


def field_step(triple, root, direction):
    output = defaultdict(int)
    for pos in range(3):
        move = vstep(triple[pos], root, direction)
        if move is None:
            continue
        index, coefficient = move
        new = list(triple)
        new[pos] = index
        if len(set(new)) != 3:
            continue
        inversions = sum(new[a] > new[b] for a in range(3) for b in range(a + 1, 3))
        output[TRI[tuple(sorted(new))]] += coefficient * (-1 if inversions & 1 else 1)
    return output


def act(state, root, direction):
    output = defaultdict(Fraction)
    for key, coefficient in state.items():
        vector, triple_index = divmod(key, 165)
        move = vstep(vector, root, direction)
        if move is not None:
            output[move[0] * 165 + triple_index] += coefficient * move[1]
        for new_triple, factor in field_step(TRIPLES[triple_index], root, direction).items():
            output[vector * 165 + new_triple] += coefficient * factor
    return {key: value for key, value in output.items() if value}


def sub(left, right, scalar):
    result = defaultdict(Fraction, left)
    for key, value in right.items():
        result[key] -= scalar * value
    return {key: value for key, value in result.items() if value}


def wedge_order(indices):
    if len(set(indices)) != len(indices):
        return None
    inversions = sum(indices[a] > indices[b] for a in range(len(indices)) for b in range(a + 1, len(indices)))
    return tuple(sorted(indices)), (-1 if inversions & 1 else 1)


def contraction(state):
    result = defaultdict(Fraction)
    for key, coefficient in state.items():
        vector, triple_index = divmod(key, 165)
        triple = TRIPLES[triple_index]
        dual = 5 if vector == 5 else 10 - vector
        metric = 2 if vector == 5 else 1
        for position, index in enumerate(triple):
            if index == dual:
                pair = triple[:position] + triple[position + 1 :]
                result[pair] += coefficient * metric * (-1 if position & 1 else 1)
    return {key: value for key, value in result.items() if value}


def wedge(state):
    result = defaultdict(Fraction)
    for key, coefficient in state.items():
        vector, triple_index = divmod(key, 165)
        ordered = wedge_order((vector,) + TRIPLES[triple_index])
        if ordered is not None:
            four, sign = ordered
            result[four] += coefficient * sign
    return {key: value for key, value in result.items() if value}


def contraction_dual(pair):
    result = defaultdict(Fraction)
    for vector in range(11):
        dual = 5 if vector == 5 else 10 - vector
        scale = Fraction(1, 2) if vector == 5 else Fraction(1)
        ordered = wedge_order((dual,) + pair)
        if ordered is None:
            continue
        triple, sign = ordered
        result[vector * 165 + TRI[triple]] += scale * sign
    return dict(result)


highest_key = 0 * 165 + TRI[(0, 1, 2)]
highest = {highest_key: Fraction(1)}
assert not wedge(highest) and not contraction(highest)
assert all(not act(highest, root, 1) for root in range(5))

gauge_key = 5 * 165 + TRI[(0, 1, 5)]
gauge = {gauge_key: Fraction(1)}
assert not wedge(gauge)
trace = contraction(gauge)
assert trace == {(0, 1): Fraction(2)}
target = sub(gauge, contraction_dual((0, 1)), Fraction(2, 9))
assert not wedge(target) and not contraction(target)


def add_basis(rows, vector, path):
    work = vector
    combo = {path: Fraction(1)}
    for pivot, row, source in rows:
        factor = work.get(pivot, 0)
        if factor:
            work = sub(work, row, factor)
            combo = sub(combo, source, factor)
    if not work:
        return False
    pivot = min(work)
    factor = work[pivot]
    rows.append((pivot, {k: v / factor for k, v in work.items()}, {k: v / factor for k, v in combo.items()}))
    rows.sort(key=lambda item: item[0])
    return True


bases = {(0, 0, 0, 0, 0): [(highest, ())]}
rows = {(0, 0, 0, 0, 0): [(highest_key, highest, {(): Fraction(1)})]}
for depth in range(sum(NEED)):
    for counts, vectors in list(bases.items()):
        if sum(counts) != depth:
            continue
        for vector, path in vectors:
            for root in range(5):
                if counts[root] >= NEED[root]:
                    continue
                nxt = tuple(counts[i] + (i == root) for i in range(5))
                image = act(vector, root, -1)
                if not image:
                    continue
                basis = rows.setdefault(nxt, [])
                new_path = path + (root,)
                if add_basis(basis, image, new_path):
                    bases.setdefault(nxt, []).append((image, new_path))

assert NEED in rows
remainder = target
expression = {}
for pivot, row, source in rows[NEED]:
    factor = remainder.get(pivot, 0)
    if factor:
        remainder = sub(remainder, row, factor)
        expression = sub(expression, source, -factor)
assert not remainder
check = {}
for path, coefficient in expression.items():
    state = highest
    for root in path:
        state = act(state, root, -1)
    check = sub(check, state, -coefficient)
assert check == target

report = {
    "schema": "p06-a3-q1-hook-gauge-pbw-v1",
    "hook_label": "10100",
    "hook_highest": "v1 tensor (v1 wedge v2 wedge v3)",
    "highest_weight_doubled": [4, 2, 2, 0, 0],
    "gauge_input": "z tensor (v1 wedge v2 wedge z)",
    "projector": "P_hook = I - (1/4) w_star w - (1/9) c_star c",
    "metric": "<v_i,v_-i>=1, <z,z>=2",
    "target_weight_doubled": [2, 2, 0, 0, 0],
    "lowering_multiplicities": list(NEED),
    "target_hook_support": len(target),
    "target_weight_basis_rank": len(rows[NEED]),
    "nonzero_paths": len(expression),
    "pbw_expression": [
        [list(path), value.numerator, value.denominator]
        for path, value in sorted(expression.items())
    ],
    "source_fixture": "data/eleven_dimensional_spinor_bridge/level14_10100_highest_weight_kernel.i16le",
    "scope": "Exact abstract hook CG recipe. Apply listed lowering paths to the saved theta14 10100 seed to export the gauge-highest source; no M/N or Fhat test here.",
}
(OUT / "actual-image-a3-q1-hook-gauge-pbw.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
print(json.dumps({k: v for k, v in report.items() if k != "pbw_expression"}, indent=2, sort_keys=True))
print("pbw_expression", report["pbw_expression"])


def wedge_dual(four):
    result = {}
    for position, vector in enumerate(four):
        triple = four[:position] + four[position + 1 :]
        result[vector * 165 + TRI[triple]] = Fraction(-1 if position & 1 else 1)
    return result


transverse_key = 5 * 165 + TRI[(0, 1, 2)]
transverse = {transverse_key: Fraction(1)}
assert not contraction(transverse)
assert wedge(transverse) == {(0, 1, 2, 5): Fraction(-1)}
target_t = sub(transverse, wedge_dual((0, 1, 2, 5)), Fraction(-1, 4))
assert not wedge(target_t) and not contraction(target_t)
need_t = (1, 1, 1, 1, 1)
bases_t = {(0, 0, 0, 0, 0): [(highest, ())]}
rows_t = {(0, 0, 0, 0, 0): [(highest_key, highest, {(): Fraction(1)})]}
for depth in range(sum(need_t)):
    for counts, vectors in list(bases_t.items()):
        if sum(counts) != depth:
            continue
        for vector, path in vectors:
            for root in range(5):
                if counts[root] >= need_t[root]:
                    continue
                nxt = tuple(counts[i] + (i == root) for i in range(5))
                image = act(vector, root, -1)
                if not image:
                    continue
                basis = rows_t.setdefault(nxt, [])
                new_path = path + (root,)
                if add_basis(basis, image, new_path):
                    bases_t.setdefault(nxt, []).append((image, new_path))
assert need_t in rows_t
remainder = target_t
expression_t = {}
for pivot, row, source in rows_t[need_t]:
    factor = remainder.get(pivot, 0)
    if factor:
        remainder = sub(remainder, row, factor)
        expression_t = sub(expression_t, source, -factor)
assert not remainder
check_t = {}
for path, coefficient in expression_t.items():
    state = highest
    for root in path:
        state = act(state, root, -1)
    check_t = sub(check_t, state, -coefficient)
assert check_t == target_t
report_t = {
    "schema": "p06-a3-q1-hook-transverse-pbw-v1",
    "hook_label": "10100",
    "hook_highest": "v1 tensor (v1 wedge v2 wedge v3)",
    "highest_weight_doubled": [4, 2, 2, 0, 0],
    "transverse_input": "z tensor (v1 wedge v2 wedge v3)",
    "projector": "P_hook = I - (1/4) w_star w - (1/9) c_star c",
    "target_weight_doubled": [2, 2, 2, 0, 0],
    "lowering_multiplicities": list(need_t),
    "target_hook_support": len(target_t),
    "target_weight_basis_rank": len(rows_t[need_t]),
    "nonzero_paths": len(expression_t),
    "pbw_expression": [
        [list(path), value.numerator, value.denominator]
        for path, value in sorted(expression_t.items())
    ],
    "source_fixture": "data/eleven_dimensional_spinor_bridge/level14_10100_highest_weight_kernel.i16le",
    "scope": "Exact abstract hook transverse CG recipe. Apply listed lowering paths to the saved theta14 10100 seed; no M/N or Fhat test here.",
}
(OUT / "actual-image-a3-q1-hook-transverse-pbw.json").write_text(json.dumps(report_t, indent=2, sort_keys=True) + "\n")
print(json.dumps({k: v for k, v in report_t.items() if k != "pbw_expression"}, indent=2, sort_keys=True))
print("pbw_expression_transverse", report_t["pbw_expression"])
