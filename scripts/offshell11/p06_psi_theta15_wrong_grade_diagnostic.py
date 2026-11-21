#!/usr/bin/env python3
"""Quarantined theta15 one-momentum psi source diagnostic, wrong P06 grade."""

from __future__ import annotations

import hashlib
import json
import struct
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from p06_psi_gamma_traceless_highest import WEIGHTS, LOOKUP, V, source_step


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/11d-offshell-work/P06"
DATA = ROOT / "data/eleven_dimensional_bridge"
HODGE = ROOT / "results/vector_parent_redefinition_highest_v1/20001_copy1_device.json.source15.i64le"
INVENTORY = OUT / "actual-image-psi-q1-hom-inventory.json"
G_WORDS = [(0, 1, 2, 3, 4), (0, 1, 2, 4, 3), (0, 1, 4, 3, 2),
           (0, 4, 3, 2, 1), (4, 3, 2, 1, 0)]
G_COEFF = [5, -4, 3, -2, 1]
# PBW reconstruction originally prepended roots, so these are the
# reversed tuples in actual left-to-right application order.
H_WORDS = [(0, 1, 2, 3, 4, 4, 3, 2, 1, 0),
           (0, 0, 1, 2, 3, 4, 4, 3, 2, 1),
           (0, 0, 1, 1, 2, 3, 4, 4, 3, 2),
           (0, 0, 1, 1, 2, 2, 3, 4, 4, 3),
           (0, 0, 1, 1, 2, 2, 3, 3, 4, 4)]
H_COEFF_64 = [16, -16, 12, -8, 5]


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def vector_step(vector: int, root: int, raising: bool):
    k, v = root + 1, V[vector]
    result = None
    if root < 4:
        if raising:
            if v == k + 1:
                result = (k, 1)
            elif v == -k:
                result = (-(k + 1), -1)
        else:
            if v == k:
                result = (k + 1, 1)
            elif v == -(k + 1):
                result = (-k, -1)
    else:
        if raising:
            if v == 0:
                result = (5, 2)
            elif v == -5:
                result = (0, -1)
        else:
            if v == 5:
                result = (0, 1)
            elif v == 0:
                result = (-5, -2)
    return None if result is None else (V.index(result[0]), result[1])


def field_step(state: dict[tuple[int, int, int], int], root: int, raising: bool = False):
    out = defaultdict(int)
    for (i, j, spinor), coefficient in state.items():
        for slot, vector in enumerate((i, j)):
            moved = vector_step(vector, root, raising)
            if moved is None:
                continue
            pair = [i, j]
            pair[slot] = moved[0]
            pair.sort()
            out[pair[0], pair[1], spinor] += coefficient * moved[1]
        weight = list(WEIGHTS[spinor])
        weight[root] += 2 if raising else -2
        if root < 4:
            weight[root + 1] += -2 if raising else 2
        target = LOOKUP.get(tuple(weight))
        if target is not None:
            out[i, j, target] += coefficient
    return {key: value for key, value in out.items() if value}


def add(states, coefficients):
    out = defaultdict(int)
    for state, factor in zip(states, coefficients):
        for key, value in state.items():
            out[key] += factor * value
    return {key: value for key, value in out.items() if value}


def beta(field, step):
    e4 = lambda x: step(x, 3, True)
    e5 = lambda x: step(x, 4, True)
    return add([e5(e5(e4(field))), e5(e4(e5(field))), e4(e5(e5(field)))],
               [1, -2, 1])


def field_checks():
    spinor = {(0, 10, 0): 4, (1, 9, 0): 4, (2, 8, 0): 4,
              (3, 7, 0): 4, (4, 6, 0): 4, (5, 5, 0): 1}
    highest_g = {(0, 0, 16): -2, (0, 1, 8): 2, (0, 2, 4): -2,
                 (0, 3, 2): 2, (0, 4, 1): -2, (0, 5, 0): 1}
    highest_h = {(0, 0, 0): 1}
    if any(field_step(highest_g, root, True) or field_step(highest_h, root, True)
           for root in range(5)):
        raise AssertionError("abstract highest vectors")

    def descend(highest, words, coefficients):
        states = []
        for word in words:
            state = highest
            for root in word:
                state = field_step(state, root)
            states.append(state)
        return add(states, coefficients)

    g = descend(highest_g, G_WORDS, G_COEFF)
    h64 = descend(highest_h, H_WORDS, H_COEFF_64)
    expected_g = {(0, 5, 16): -11, (1, 5, 8): 11, (2, 5, 4): -11,
                  (3, 5, 2): 11, (4, 5, 1): -11, (5, 5, 0): 5}
    expected_g.update({(i, 10 - i, 0): -2 for i in range(5)})
    expected_h64 = {(0, 5, 16): 64, (1, 5, 8): -64, (2, 5, 4): 64,
                    (3, 5, 2): -64, (4, 5, 1): 64, (5, 5, 0): 160}
    expected_h64.update({(i, 10 - i, 0): -64 for i in range(5)})
    if g != expected_g or h64 != expected_h64:
        raise AssertionError("abstract PBW projection")
    for field in (spinor, g, h64):
        if any(field_step(field, root, True) for root in range(4)) or beta(field, field_step):
            raise AssertionError("Spin10 highest field projection")
    keys = set(spinor) | set(g) | set(h64) | {(5, 5, 0)}
    if any(Fraction(1, 11) * spinor.get(key, 0) +
           Fraction(4, 143) * g.get(key, 0) +
           Fraction(4, 13 * 64) * h64.get(key, 0) != int(key == (5, 5, 0))
           for key in keys):
        raise AssertionError("p tensor p tensor epsilon decomposition")
    return {"spinor": spinor, "10001": g, "20001_scaled64": h64}


def half_weights(offset: int):
    values = [(0, 0, 0, 0, 0)] * 65536
    for mask in range(1, 65536):
        bit = (mask & -mask).bit_length() - 1
        previous = values[mask & (mask - 1)]
        values[mask] = tuple(previous[a] + WEIGHTS[offset + bit][a] for a in range(5))
    return values


def weight_basis(degree, target, left, right_groups):
    result = []
    for mask, weight in enumerate(left):
        need = tuple(target[a] - weight[a] for a in range(5))
        result.extend(mask | (other << 16)
                      for other in right_groups.get((degree - mask.bit_count(), need), ()))
    result.sort()
    return result


def load(path, width, degree, target, left, right_groups):
    masks = weight_basis(degree, target, left, right_groups)
    blob = path.read_bytes()
    if len(blob) != len(masks) * width:
        raise AssertionError(f"archive weight basis {path.name}")
    values = struct.unpack(f"<{len(masks)}{'h' if width == 2 else 'q'}", blob)
    state = {mask: value for mask, value in zip(masks, values) if value}
    if not state or any(source_step(state, root, True) for root in range(5)):
        raise AssertionError(f"archive highest seed {path.name}")
    return state, len(masks)


def descend(seed, words, coefficients):
    cache = {(): seed}
    states = []
    for word in words:
        for depth in range(1, len(word) + 1):
            prefix = word[:depth]
            if prefix not in cache:
                cache[prefix] = source_step(cache[prefix[:-1]], prefix[-1])
        states.append(cache[word])
    return add(states, coefficients)


def main():
    if json.loads(INVENTORY.read_text())["gauge_active_symmetric_columns"] != 1:
        raise AssertionError("q1 Hom inventory drift")
    fields = field_checks()
    left, right = half_weights(0), half_weights(16)
    right_groups = defaultdict(list)
    for mask, weight in enumerate(right):
        right_groups[mask.bit_count(), weight].append(mask)
    paths = [DATA / "00001_highest_weight_kernel_1.i16le",
             DATA / "00001_highest_weight_kernel_2.i16le",
             DATA / "10001_highest_weight_kernel.i16le", HODGE]
    labels = [(1, 1, 1, 1, 1), (1, 1, 1, 1, 1),
              (3, 1, 1, 1, 1), (5, 1, 1, 1, 1)]
    widths = [2, 2, 2, 8]
    seeds = []
    basis_sizes = []
    for path, label, width in zip(paths, labels, widths):
        seed, n = load(path, width, 15, label, left, right_groups)
        seeds.append(seed)
        basis_sizes.append(n)
    sources = [seeds[0], seeds[1],
               descend(seeds[2], G_WORDS, G_COEFF),
               descend(seeds[3], H_WORDS, H_COEFF_64)]
    for source in sources[2:]:
        if not source or any(source_step(source, root, True) for root in range(4)):
            raise AssertionError("derived Spin10 highest source")
        if beta(source, source_step):
            raise AssertionError("derived fifth Spin10 highest source")
    for source in sources:
        if any(mask.bit_count() != 15 for mask in source):
            raise AssertionError("source grade")
    payload = bytearray(b"P06PSQ1V" + struct.pack("<I", len(sources)))
    for source in sources:
        payload.extend(struct.pack("<I", len(source)))
        for mask, value in sorted(source.items()):
            if not -(1 << 63) <= value < 1 << 63:
                raise AssertionError("coefficient overflow")
            payload.extend(struct.pack("<Iq", mask, value))
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / "actual-image-psi-theta15-wrong-grade-four-sources.bin"
    path.write_bytes(payload)
    report = {
        "schema": "p06-psi-theta15-wrong-grade-diagnostic-v1",
        "grading_admissible": False,
        "base_theta_degree": 17,
        "candidate_theta_degree": 15,
        "momentum_degree": 1,
        "candidate_theta_minus_twice_momentum": 13,
        "required_theta_minus_twice_momentum": 17,
        "inventory_sha256": sha(INVENTORY),
        "source_fixtures": [{"path": str(path.relative_to(ROOT)), "sha256": sha(path),
                             "basis_size": n} for path, n in zip(paths, basis_sizes)],
        "source_order": ["00001 copy1", "00001 copy2", "10001 copy1", "20001 copy1"],
        "field_gauge_decomposition": "z tensor z tensor e0 = S/11 + 4 G/143 + 4 H/13, with H source recipe scaled by 64",
        "gauge_active_columns": 4,
        "source_support": [len(source) for source in sources],
        "source_max_abs": [max(map(abs, source.values())) for source in sources],
        "source_d5_highest_checks": 10,
        "payload_sha256": hashlib.sha256(payload).hexdigest(),
        "boundary": "Wrong source-lift grade for P06. This theta15 one-momentum payload is quarantined and must not enter a P06 Ward matrix; correct q1 level is theta19 with one gauge-active and three gauge-inert channels.",
    }
    (OUT / "actual-image-psi-theta15-wrong-grade-four-sources.json").write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "source_support": report["source_support"],
                      "payload_sha256": report["payload_sha256"]}))


if __name__ == "__main__":
    main()
