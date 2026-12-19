#!/usr/bin/env python3
"""Independently reconstruct the fourteen physical rows of the W320 separator."""

import hashlib
import itertools
import json
import math
import mmap
import struct
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
from certify_charge_channel_basis import product
from p04_aux330_composition_screen import ETA, IDENTITY, gamma_data, word
from p04_aux65_composition_screen import source_coefficients as hook1_source
from p04_aux_hook_projector import hook

BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
SOURCE = BASE / "w320_fixed_return_gauge_reverse_separator_v1.json"
SCAN = BASE / "w320_projected_gauge_rank_search_32768_v1.json"
PREVIOUS = BASE / "w320_allaux_gauge_selected_exact_v1.json"
LAYOUT = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"
SOLUTION = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"
OUT = BASE / "w320_fixed_return_physical_rows_independent_v1.json"
G, C = gamma_data()
FORM_ORDERS = list(itertools.permutations("Apu"))
H1_ORDERS = list(itertools.permutations("abpu"))
HOOK_ORDERS = [("A", "p", "i", "u"), ("A", "p", "u", "i"),
               ("i", "p", "u", "A"), ("p", "A", "u", "i")]
INDEX = {f"form{k}": list(itertools.combinations(range(11), k)) for k in (1, 2, 3)}
INDEX["hook1"] = list(itertools.combinations_with_replacement(range(11), 2))
for k in (2, 3):
    INDEX[f"hook{k}"] = [(i, axes) for i in range(11)
                         for axes in itertools.combinations(range(11), k)]


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def charged_pair(axes, epsilon):
    return product(C, word(G, axes))[epsilon]


def action(name, index, order, alpha, swap=False):
    axes = INDEX[name][index]
    result = [0] * 352
    for vector in range(11):
        if name.startswith("form"):
            factors = {"A": word(G, axes), "p": G[0], "u": G[vector]}
            metric = ETA[vector]
            for axis in axes:
                metric *= ETA[axis]
        elif name == "hook1":
            a, b = axes
            factors = {"a": G[b if swap else a], "b": G[a if swap else b],
                       "p": G[0], "u": G[vector]}
            metric = ETA[vector] * ETA[a] * ETA[b]
        else:
            i, blade = axes
            factors = {"A": word(G, blade), "p": G[0],
                       "i": G[i], "u": G[vector]}
            metric = ETA[vector] * ETA[i]
            for axis in blade:
                metric *= ETA[axis]
        matrix = IDENTITY
        for label in order:
            matrix = product(matrix, factors[label])
        spin, sign = matrix[alpha]
        result[32 * vector + spin] += metric * sign
    return result


@lru_cache(maxsize=None)
def direct_y(name, index, q, alpha):
    orders = FORM_ORDERS if name.startswith("form") else H1_ORDERS if name == "hook1" else HOOK_ORDERS
    result = action(name, index, orders[q], alpha)
    if name == "hook1" and INDEX[name][index][0] != INDEX[name][index][1]:
        other = action(name, index, orders[q], alpha, swap=True)
        result = [x + y for x, y in zip(result, other)]
    return tuple(result)


@lru_cache(maxsize=None)
def source_terms(name, epsilon, beta):
    if name == "form0":
        got, sign = charged_pair((0,), epsilon)
        return ((0, 0, sign),) if got == beta else ()
    result = []
    if name.startswith("form"):
        for j, axes in enumerate(INDEX[name]):
            if 0 in axes:
                place = axes.index(0)
                other = axes[:place] + axes[place + 1:]
                got, sign = charged_pair(other, epsilon)
                if got == beta:
                    result.append((0, j, sign * ETA[0] * (-1 if place % 2 else 1)))
            else:
                got, sign = charged_pair((0,) + axes, epsilon)
                if got == beta:
                    result.append((1, j, sign))
    elif name == "hook1":
        result.extend((0, j, sign) for j, got, sign in hook1_source(C, G, 0, epsilon)
                      if got == beta and sign)
    else:
        k = int(name[-1])
        for j, (i, axes) in enumerate(INDEX[name]):
            sign = hook(k, i, axes, 0, epsilon).get(beta, 0)
            if sign:
                result.append((0, j, sign))
    return tuple(result)


def projected(source):
    result = [11 * value for value in source]
    for vector in range(11):
        for spin in range(32):
            value = source[32 * vector + spin]
            if not value:
                continue
            target, sign = G[vector][spin]
            for other_vector in range(11):
                other_spin, other_sign = G[other_vector][target]
                result[32 * other_vector + other_spin] -= (
                    value * sign * ETA[other_vector] * other_sign)
    return result


def main():
    assert not OUT.exists()
    separator, scan, previous, solution = [json.loads(path.read_text())
                                          for path in (SOURCE, SCAN, PREVIOUS, SOLUTION)]
    assert all(item["passed"] for item in (separator, scan, previous, solution))
    assert scan["projected_gauge_rank_mod_prime"] == 14
    labels = [tuple(item) for item in previous["labels"]]
    assert len(labels) == 69
    selected = separator["separator_input_rows"]
    gauge_checks = reverse_checks = 0
    for descriptor, saved in selected.items():
        if not descriptor.startswith("gauge:"):
            continue
        index = int(descriptor.split(":")[1])
        triple, coordinate, _, _ = scan["pivot_rows"][index]
        alpha, beta, epsilon = triple
        fresh = []
        for name, copy, order in labels:
            raw = [0] * 352
            if name == "form0":
                for _, _, sign in source_terms(name, epsilon, beta):
                    raw[alpha] += sign
            else:
                for kind, j, sign in source_terms(name, epsilon, beta):
                    if kind == copy:
                        y = direct_y(name, j, order, alpha)
                        for i, value in enumerate(y):
                            if value:
                                raw[i] += sign * value
            fresh.append(projected(raw)[coordinate])
        assert [int(value) for value in saved] == fresh + [0], descriptor
        gauge_checks += 1

    layout = json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
    binary = ROOT / layout["path"]
    assert sha(binary) == layout["sha256"]
    offset = next(item["offset"] for item in layout["arrays"] if item["name"] == "BF")
    with binary.open("rb") as stream, mmap.mmap(stream.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        start = 175 * 352
        bf = [(i, value) for i in range(352)
              if (value := struct.unpack_from("<i", raw, offset + 4 * (start + i))[0])]

    def pairing(vector):
        return sum(vector[i] * value for i, value in bf)

    coefficients = {item["irrep"]: item["coefficient_matrix"]
                    for item in solution["per_irrep"]}
    for descriptor, saved in selected.items():
        if not descriptor.startswith("reverse:"):
            continue
        _, name, copy_text, index_text = descriptor.split(":")
        copy, index = int(copy_text), int(index_text)
        scale = math.lcm(*(Fraction(value).denominator
                           for row in coefficients[name] for value in row))
        old = [0] * 352
        fresh = [0] * 70
        for q in range(len(FORM_ORDERS)):
            y = direct_y(name, index, q, 0)
            coefficient = int(Fraction(coefficients[name][copy][q]) * scale)
            for i, value in enumerate(y):
                if value:
                    old[i] += coefficient * value
            fresh[labels.index((name, copy, q))] = scale * pairing(projected(y))
        fresh[69] = -11 * pairing(old)
        assert [int(value) for value in saved] == fresh, descriptor
        reverse_checks += 1
    assert gauge_checks == 10 and reverse_checks == 4
    result = {
        "schema": "direct-p04-w320-fixed-return-physical-rows-independent-v1",
        "passed": True,
        "independently_replayed_gauge_rows": gauge_checks,
        "independently_replayed_reverse_rows": reverse_checks,
        "full_source_channels_per_row": 69,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SOURCE, SCAN, PREVIOUS, SOLUTION, LAYOUT, binary,
                                      Path(__file__))},
        "scope": "Independent Clifford, hook and archived BF assembly of every physical row used by the exact fixed-return gauge/reverse separator. The separate rowspace audit proves the contradiction. Other W320 return maps, new fermions and full closure remain open.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), gauge_checks, reverse_checks)


if __name__ == "__main__":
    main()
