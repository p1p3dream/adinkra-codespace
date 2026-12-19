#!/usr/bin/env python3
"""Exact Spin10 gauge-highest vector in the theta17 10001 source copy."""

from __future__ import annotations

import hashlib
import itertools
import json
import struct
from collections import defaultdict
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "data/eleven_dimensional_spinor_bridge/level17_10001_highest_weight_kernel.i16le"
OUT = ROOT / "docs/11d-offshell-work/P06"
SOURCE_SHA = "1fb0a6d1169313ec5c0f5644a75a445b5cb61cbea2e58380fd98231f6879735a"
V = [1, 2, 3, 4, 5, 0, -5, -4, -3, -2, -1]
WORDS = [(0, 1, 2, 3, 4), (0, 1, 2, 4, 3), (0, 1, 4, 3, 2),
         (0, 4, 3, 2, 1), (4, 3, 2, 1, 0)]
COEFFICIENTS = [5, -4, 3, -2, 1]


def weight(i: int) -> tuple[int, ...]:
    return tuple(1 if not (i >> (4 - a)) & 1 else -1 for a in range(5))


WEIGHTS = [weight(i) for i in range(32)]
LOOKUP = {w: i for i, w in enumerate(WEIGHTS)}


def field_step(state: dict[tuple[int, int], int], root: int, raising: bool = False):
    out = defaultdict(int)
    k = root + 1
    for (vector, spinor), coefficient in state.items():
        v = V[vector]
        moved = None
        if root < 4:
            if raising:
                if v == k + 1:
                    moved = (k, 1)
                elif v == -k:
                    moved = (-(k + 1), -1)
            else:
                if v == k:
                    moved = (k + 1, 1)
                elif v == -(k + 1):
                    moved = (-k, -1)
        else:
            if raising:
                if v == 0:
                    moved = (5, 2)
                elif v == -5:
                    moved = (0, -1)
            else:
                if v == 5:
                    moved = (0, 1)
                elif v == 0:
                    moved = (-5, -2)
        if moved is not None:
            out[V.index(moved[0]), spinor] += coefficient * moved[1]
        w = list(WEIGHTS[spinor])
        w[root] += 2 if raising else -2
        if root < 4:
            w[root + 1] += -2 if raising else 2
        next_spinor = LOOKUP.get(tuple(w))
        if next_spinor is not None:
            out[vector, next_spinor] += coefficient
    return {key: value for key, value in out.items() if value}


def source_step(state: dict[int, int], root: int, raising: bool = False):
    out = defaultdict(int)
    move = [None] * 32
    for i in range(32):
        w = list(WEIGHTS[i])
        w[root] += 2 if raising else -2
        if root < 4:
            w[root + 1] += -2 if raising else 2
        move[i] = LOOKUP.get(tuple(w))
    for mask, coefficient in state.items():
        remaining = mask
        while remaining:
            bit = (remaining & -remaining).bit_length() - 1
            remaining &= remaining - 1
            target = move[bit]
            if target is None or mask >> target & 1:
                continue
            low, high = sorted((bit, target))
            between = mask & (((1 << high) - 1) ^ ((1 << (low + 1)) - 1))
            out[mask ^ (1 << bit) ^ (1 << target)] += coefficient * (-1 if between.bit_count() & 1 else 1)
    return {key: value for key, value in out.items() if value}


def combination(states, coefficients):
    out = defaultdict(int)
    for state, factor in zip(states, coefficients):
        for key, value in state.items():
            out[key] += factor * value
    return {key: value for key, value in out.items() if value}


def nullspace(matrix: list[list[int]]):
    rows = [[Fraction(value) for value in row] for row in matrix]
    pivots = []
    rank = 0
    n = len(rows[0])
    for col in range(n):
        pivot = next((i for i in range(rank, len(rows)) if rows[i][col]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        factor = rows[rank][col]
        rows[rank] = [value / factor for value in rows[rank]]
        for i in range(len(rows)):
            if i != rank and rows[i][col]:
                factor = rows[i][col]
                rows[i] = [a - factor * b for a, b in zip(rows[i], rows[rank])]
        pivots.append(col)
        rank += 1
    kernel = []
    for free in range(n):
        if free in pivots:
            continue
        vector = [Fraction(0)] * n
        vector[free] = 1
        for row, col in enumerate(pivots):
            vector[col] = -rows[row][free]
        kernel.append(vector)
    return rank, kernel


def main():
    if hashlib.sha256(SOURCE.read_bytes()).hexdigest() != SOURCE_SHA:
        raise AssertionError("source seed drift")
    field_high = {(0, 0): 1}
    if any(field_step(field_high, r, True) for r in range(5)):
        raise AssertionError("not a B5 highest vector")
    fields = []
    for word in WORDS:
        state = field_high
        for root in word:
            state = field_step(state, root)
        fields.append(state)
    field = combination(fields, COEFFICIENTS)
    expected = {(5, 0): 5, (4, 1): 1, (3, 2): -1,
                (2, 4): 1, (1, 8): -1, (0, 16): 1}
    if field != expected:
        raise AssertionError("field projection normalization")

    # The five PBW descendants span the 10001 weight space. The sixth
    # ambient vector is the 00001 gamma-trace channel.
    coordinates = sorted(set().union(*(set(x) for x in fields)))
    all_field = [{coordinate: 1} for coordinate in coordinates]
    image_keys = sorted(set().union(*(set(field_step(x, r, True)) for x in all_field for r in range(5))))
    matrix = [[field_step(x, r, True).get(key, 0) for x in all_field]
              for r in range(5) for key in image_keys]
    rank, spinor_kernel = nullspace(matrix)
    if rank != 5 or len(spinor_kernel) != 1:
        raise AssertionError("unexpected spinor trace space")
    trace = {key: spinor_kernel[0][i] for i, key in enumerate(coordinates)}
    if trace[(0, 16)] != -2 or trace[(5, 0)] != 1:
        raise AssertionError("trace normalization drift")
    # The bare gauge vector z tensor epsilon_0 is not the B5 spinor
    # trace highest vector, so it has a nonzero 10001 projection.
    if len(trace) != 6 or any(trace[key] == 0 for key in coordinates):
        raise AssertionError("gauge vector projection not established")
    if any(Fraction(2, 11) * field.get(key, 0) + Fraction(1, 11) * trace.get(key, 0)
           != int(key == (5, 0)) for key in coordinates):
        raise AssertionError("gauge vector decomposition")
    if any(field_step(field, r, True) for r in range(4)):
        raise AssertionError("not highest for the first four D5 roots")
    e4 = lambda x: field_step(x, 3, True)
    e5 = lambda x: field_step(x, 4, True)
    beta = combination([e5(e5(e4(field))), e5(e4(e5(field))), e4(e5(e5(field)))], [1, -2, 1])
    if beta:
        raise AssertionError("not highest for the fifth D5 root")

    half_weights = []
    for offset in (0, 16):
        values = [(0, 0, 0, 0, 0)] * 65536
        for mask in range(1, 65536):
            bit = (mask & -mask).bit_length() - 1
            previous = values[mask & (mask - 1)]
            values[mask] = tuple(previous[a] + WEIGHTS[offset + bit][a] for a in range(5))
        half_weights.append(values)
    right = defaultdict(list)
    for mask, w in enumerate(half_weights[1]):
        right[(mask.bit_count(), w)].append(mask)
    target_weight = (3, 1, 1, 1, 1)
    masks = []
    for left, w in enumerate(half_weights[0]):
        need = tuple(target_weight[a] - w[a] for a in range(5))
        masks.extend(left | (r << 16) for r in right.get((17 - left.bit_count(), need), []))
    masks.sort()
    if len(masks) != 388720:
        raise AssertionError("source weight-basis size")
    coefficients = struct.unpack(f"<{len(masks)}h", SOURCE.read_bytes())
    seed = {mask: coefficient for mask, coefficient in zip(masks, coefficients) if coefficient}
    if len(seed) != 260267 or any(source_step(seed, r, True) for r in range(5)):
        raise AssertionError("source highest fixture failed")

    cache = {(): seed}
    descendants = []
    for word in WORDS:
        for count in range(1, len(word) + 1):
            prefix = word[:count]
            if prefix not in cache:
                cache[prefix] = source_step(cache[prefix[:-1]], prefix[-1])
        descendants.append(cache[word])
    projected = combination(descendants, COEFFICIENTS)
    if not projected:
        raise AssertionError("projected source vanished")
    if any(mask.bit_count() != 17 for mask in projected):
        raise AssertionError("source exterior degree")
    if any(tuple(sum(WEIGHTS[i][a] for i in range(32) if mask >> i & 1)
                 for a in range(5)) != (1, 1, 1, 1, 1) for mask in projected):
        raise AssertionError("source D5-highest weight")
    if any(source_step(projected, r, True) for r in range(4)):
        raise AssertionError("projected source not D5 highest on first roots")
    e4s = lambda x: source_step(x, 3, True)
    e5s = lambda x: source_step(x, 4, True)
    beta_source = combination([e5s(e5s(e4s(projected))),
                               e5s(e4s(e5s(projected))),
                               e4s(e5s(e5s(projected)))], [1, -2, 1])
    if beta_source:
        raise AssertionError("projected source not D5 highest on fifth root")
    payload = bytearray(b"P06PSGH1" + struct.pack("<I", len(projected)))
    for mask, coefficient in sorted(projected.items()):
        if not -(1 << 63) <= coefficient < 1 << 63:
            raise AssertionError("coefficient overflow")
        payload.extend(struct.pack("<Iq", mask, coefficient))
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / "actual-image-psi-10001-gauge-highest.bin"
    path.write_bytes(payload)
    receipt = {
        "schema": "p06-psi-10001-gauge-highest-v1",
        "source_fixture_sha256": SOURCE_SHA,
        "field_highest": [0, 0],
        "pbw_words": [list(word) for word in WORDS],
        "pbw_coefficients": COEFFICIENTS,
        "field_projection": [[list(key), value] for key, value in sorted(field.items())],
        "gamma_trace_highest": [[list(key), str(value)] for key, value in sorted(trace.items())],
        "bare_gauge_vector_decomposition": "z tensor epsilon_0 = (2/11) projected_10001 + (1/11) gamma_trace_highest",
        "source_highest_support": len(seed),
        "source_projected_support": len(projected),
        "source_projected_max_abs": max(map(abs, projected.values())),
        "source_projected_gcd": __import__("math").gcd(*projected.values()),
        "source_d5_highest_checks": 5,
        "payload_sha256": hashlib.sha256(payload).hexdigest(),
        "scope": "One exact Spin10 gauge-highest vector in theta17 10001 before Fhat120; not a full psi Ward identity or constrained-source retention.",
    }
    receipt_path = OUT / "actual-image-psi-10001-gauge-highest.json"
    receipt_path.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "support": len(projected), "payload_sha256": receipt["payload_sha256"]}))


if __name__ == "__main__":
    main()
