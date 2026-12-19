#!/usr/bin/env python3
"""Abstract q2 inert 144 highest paths in Sym2(V) tensor V tensor S32."""

import json
import math
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from p06_psi_gamma_traceless_highest import LOOKUP, V, WEIGHTS


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/11d-offshell-work/P06/actual-image-psi-q2-inert-abstract-144.json"
PRIME = 2147483647
VECTOR_WEIGHT = [tuple(2 if value == axis + 1 else -2 if value == -(axis + 1) else 0
                       for axis in range(5)) for value in V]
TARGETS = {"01001": ((3, 3, 1, 1, 1), (0, 1, 1, 1, 1)),
           "11001": ((5, 3, 1, 1, 1), (1, 2, 2, 2, 2))}


def weight(key):
    a, b, c, spinor = key
    return tuple(VECTOR_WEIGHT[a][axis] + VECTOR_WEIGHT[b][axis]
                 + VECTOR_WEIGHT[c][axis] + WEIGHTS[spinor][axis]
                 for axis in range(5))


def step(state, root, raising=False):
    out = defaultdict(int)
    k = root + 1
    for (a, b, c, spinor), coefficient in state.items():
        for slot, index in enumerate((a, b, c)):
            vector = V[index]
            moved = None
            if root < 4:
                if raising:
                    if vector == k + 1:
                        moved = (k, 1)
                    elif vector == -k:
                        moved = (-(k + 1), -1)
                else:
                    if vector == k:
                        moved = (k + 1, 1)
                    elif vector == -(k + 1):
                        moved = (-k, -1)
            elif raising:
                if vector == 0:
                    moved = (5, 2)
                elif vector == -5:
                    moved = (0, -1)
            elif vector == 5:
                moved = (0, 1)
            elif vector == 0:
                moved = (-5, -2)
            if moved is not None:
                triple = [a, b, c]
                triple[slot] = V.index(moved[0])
                triple[:2] = sorted(triple[:2])
                out[(*triple, spinor)] += coefficient * moved[1]
        shifted = list(WEIGHTS[spinor])
        shifted[root] += 2 if raising else -2
        if root < 4:
            shifted[root + 1] += -2 if raising else 2
        target = LOOKUP.get(tuple(shifted))
        if target is not None:
            out[a, b, c, target] += coefficient
    return {key: value for key, value in out.items() if value}


def combine(states, coefficients):
    out = defaultdict(int)
    for state, factor in zip(states, coefficients):
        for key, value in state.items():
            out[key] += factor * value
    return {key: value for key, value in out.items() if value}


def d5_fifth(state):
    e3 = lambda x: step(x, 3, True)
    e4 = lambda x: step(x, 4, True)
    return combine((e4(e4(e3(state))), e4(e3(e4(state))), e3(e4(e4(state)))),
                   (1, -2, 1))


def nullspace(columns):
    keys = sorted(set().union(*(set(column) for column in columns)))
    rows = [[Fraction(column.get(key, 0)) for column in columns] for key in keys]
    pivot_columns = []
    lead = 0
    for col in range(len(columns)):
        pivot = next((i for i in range(lead, len(rows)) if rows[i][col]), None)
        if pivot is None:
            continue
        rows[lead], rows[pivot] = rows[pivot], rows[lead]
        scale = rows[lead][col]
        rows[lead] = [value / scale for value in rows[lead]]
        for i in range(len(rows)):
            if i != lead and rows[i][col]:
                factor = rows[i][col]
                rows[i] = [a - factor*b for a, b in zip(rows[i], rows[lead])]
        pivot_columns.append(col)
        lead += 1
    answer = []
    for free in (i for i in range(len(columns)) if i not in pivot_columns):
        vector = [Fraction(0)] * len(columns)
        vector[free] = 1
        for row, col in enumerate(pivot_columns):
            vector[col] = -rows[row][free]
        denominator = math.lcm(*(value.denominator for value in vector))
        integer = [int(value * denominator) for value in vector]
        content = math.gcd(*integer)
        integer = [value // content for value in integer]
        if next(value for value in integer if value) < 0:
            integer = [-value for value in integer]
        answer.append(integer)
    return answer


def highest(label, target):
    keys = [(a, b, c, spinor) for a in range(11) for b in range(a, 11)
            for c in range(11) for spinor in range(32)
            if weight((a, b, c, spinor)) == target]
    columns = []
    for key in keys:
        singleton = {key: 1}
        columns.append({(root, raised): value for root in range(5)
                        for raised, value in step(singleton, root, True).items()})
    kernel = nullspace(columns)
    assert len(kernel) == 1
    state = combine([{key: 1} for key in keys], kernel[0])
    assert all(not step(state, root, True) for root in range(5))
    return state


def add_basis(basis, state, word):
    row = {key: value % PRIME for key, value in state.items() if value % PRIME}
    for pivot, normalized, _, _ in basis:
        coefficient = row.get(pivot, 0)
        if coefficient:
            for key, value in normalized.items():
                updated = (row.get(key, 0) - coefficient * value) % PRIME
                if updated:
                    row[key] = updated
                else:
                    row.pop(key, None)
    if not row:
        return False
    pivot = min(row)
    inverse = pow(row[pivot], -1, PRIME)
    normalized = {key: (value * inverse) % PRIME for key, value in row.items()}
    basis.append((pivot, normalized, state, word))
    return True


def descendant_basis(seed, maxima):
    zero = (0, 0, 0, 0, 0)
    layers = {zero: []}
    add_basis(layers[zero], seed, ())
    for depth in range(sum(maxima)):
        for counts, basis in list(layers.items()):
            if sum(counts) != depth:
                continue
            for _, _, state, word in basis:
                for root in range(5):
                    if counts[root] == maxima[root]:
                        continue
                    next_counts = list(counts)
                    next_counts[root] += 1
                    target = tuple(next_counts)
                    lowered = step(state, root)
                    if lowered:
                        add_basis(layers.setdefault(target, []), lowered, word + (root,))
    return layers[maxima], {str(counts): len(basis) for counts, basis in layers.items()}


def main():
    output = {}
    for label, (target, maxima) in TARGETS.items():
        seed = highest(label, target)
        basis, layer_ranks = descendant_basis(seed, maxima)
        states = [entry[2] for entry in basis]
        paths = [entry[3] for entry in basis]
        raising_columns = [{(root, key): value for root in range(4)
                            for key, value in step(state, root, True).items()}
                           | {(4, key): value for key, value in d5_fifth(state).items()}
                           for state in states]
        kernel = nullspace(raising_columns)
        assert len(kernel) == 1
        field = combine(states, kernel[0])
        assert field and all(weight(key) == (3, 1, 1, 1, 1) for key in field)
        assert all(not step(field, root, True) for root in range(4)) and not d5_fifth(field)
        central = field.get((5, 5, 0, 0), 0)
        assert central, f"{label}: physical z² v1 e0 has zero target projection"
        output[label] = {
            "highest": [[list(key), value] for key, value in sorted(seed.items())],
            "lowering_counts": maxima,
            "target_weight_doubled": [3, 1, 1, 1, 1],
            "weight_space_path_rank": len(basis),
            "layer_ranks": layer_ranks,
            "paths_left_to_right": [{"word": list(word), "coefficient": factor}
                                     for word, factor in zip(paths, kernel[0]) if factor],
            "field_support": len(field),
            "field_central_z2_v1_e0_coefficient": central,
            "field_max_abs": max(map(abs, field.values())),
            "d5_raising_checks": 5,
        }
        print(label, "path rank", len(basis), "kernel paths", sum(bool(x) for x in kernel[0]),
              "central", central, flush=True)
    OUT.write_text(json.dumps({"schema": "p06-psi-q2-inert-abstract-144-v1",
                               "passed": True, "targets": output,
                               "scope": "Abstract nonzero 144 Clebsch and exact PBW recipe. No theta21 source export, M/N, or Fhat result."},
                              indent=2, sort_keys=True) + "\n")
    print(OUT)


if __name__ == "__main__":
    main()
