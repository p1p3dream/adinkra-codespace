#!/usr/bin/env python3
"""Exact sparse leading scalar contraction for the H-frame vector parent."""

from __future__ import annotations

import hashlib
import json
import struct
from functools import lru_cache
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "results/direct_splitting_grade14_hframe_k9n2_20261031/source.json"
SCREEN = ROOT / "results/direct_splitting_grade14_h_screen_join_20261031/receipt.json"
WEYL = ROOT / "results/direct_splitting_grade14_weyl_20261031"
JOIN = ROOT / "results/constrained_construction_fock256_join_v1/normal.json.bin"
OUT = ROOT / "results/direct_splitting_grade14_transverse_scalar_20261031/receipt.json"
SOURCE_SHA = "929b1b0932d68d01bae2eab599d4a4ffdf5b8854ef384b482cc162a709aad0bd"
SCREEN_SHA = "f2098e579ef966cfabdc9592e76394dda8b9d11b5176b434af44f14285038a68"
WEYL_SHA = "bd202702127f1e69d297eb83c9ce932003e60925fd185b7a3c1f8bbd6aa78b07"
JOIN_SHA = "07f9205cd5c80c85d8e1955e968f0e14715d41a747cb523487857d81e3893780"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def zadd(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
    return a[0] + b[0], a[1] + b[1]


def zmul(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def zscale(a: tuple[int, int], n: int) -> tuple[int, int]:
    return a[0] * n, a[1] * n


def g_act(generator: int, state: int) -> tuple[int, int]:
    bit = generator if generator < 8 else 15 - generator
    annihilator = generator < 8
    if bool(state & (1 << bit)) != annihilator:
        return 0, state
    sign = -1 if (state & ((1 << bit) - 1)).bit_count() & 1 else 1
    if annihilator:
        metric = 1 if (bit & 5).bit_count() & 1 else -1
        sign *= 2 * metric
    return sign, state ^ (1 << bit)


def prime_act(generator: int, state: int) -> tuple[int, int]:
    coefficient, output = g_act(generator, state)
    if coefficient and output.bit_count() & 1:
        coefficient = -coefficient
    return coefficient, output


def active_word(mask: int, state: int) -> tuple[int, int]:
    coefficient = 1
    for generator in range(15, -1, -1):
        if mask & (1 << generator):
            step, state = g_act(generator, state)
            if not step:
                return 0, state
            coefficient *= step
    if state.bit_count() & 1:
        coefficient = -coefficient  # left radical r_gamma supplies active Pi
    return coefficient, state


def radial_b(a: int, b: int) -> int:
    return (-1 if (a & 5).bit_count() & 1 else 1) if a + b == 15 else 0


def radial_w3(a: int, b: int, c: int, state: int) -> dict[int, int]:
    """W(r_a wedge r_b wedge r_c), using g'=Pi g and exact B_r."""
    if len({a, b, c}) != 3:
        return {}
    output: dict[int, int] = {}

    def put(steps: tuple[int, ...], factor: int) -> None:
        if not factor:
            return
        target, value = state, factor
        for generator in reversed(steps):
            step, target = prime_act(generator, target)
            value *= step
            if not value:
                return
        output[target] = output.get(target, 0) + value

    put((a, b, c), 1)
    put((c,), -radial_b(a, b))
    put((b,), radial_b(a, c))
    put((a,), -radial_b(b, c))
    return {key: value for key, value in output.items() if value}


def read_join() -> tuple[list[dict[int, tuple[int, int]]], list[dict[int, tuple[int, int]]]]:
    blob = JOIN.read_bytes()
    if blob[:8] != b"FK256J01":
        raise AssertionError("Fock join magic")
    off = 8 + 168 + 1024 * 16
    j = struct.unpack_from("<131072q", blob, off)
    inv = struct.unpack_from("<131072q", blob, off + 65536 * 16)
    rows = []
    cols = []
    for physical in range(256):
        rows.append({f: (j[2 * (physical * 256 + f)], j[2 * (physical * 256 + f) + 1])
                     for f in range(256) if j[2 * (physical * 256 + f)]
                     or j[2 * (physical * 256 + f) + 1]})
        cols.append({f: (inv[2 * (f * 256 + physical)], inv[2 * (f * 256 + physical) + 1])
                     for f in range(256) if inv[2 * (f * 256 + physical)]
                     or inv[2 * (f * 256 + physical) + 1]})
    return rows, cols


def read_l() -> list[dict[tuple[int, int], tuple[int, int]]]:
    screen = json.loads(SCREEN.read_text())
    receipt = json.loads((WEYL / "receipt.json").read_text())
    by_vector = {}
    for item in screen["physical_to_canonical_screen"]:
        for index in item:
            vector = int(index)
            if vector in by_vector:
                continue
            path = WEYL / f"physical-vector-{vector:02d}.bin"
            if sha(path) != receipt["binary_payload_sha256_by_physical_vector"][str(vector)]:
                raise AssertionError("Weyl vector drift")
            blob = path.read_bytes()
            if blob[:8] != b"V14WYL01":
                raise AssertionError("Weyl magic")
            version, declared, count, denominator, degree = struct.unpack_from("<5I", blob, 8)
            if (version, declared, denominator, degree) != (1, vector, 130, 7):
                raise AssertionError("Weyl header")
            words = {}
            for n in range(count):
                power, mask, value = struct.unpack_from("<BIq", blob, 28 + 13 * n)
                if power:
                    continue
                radical = mask & 0xFFFF
                if radical.bit_count() != 1:
                    raise AssertionError("transverse L0 radical degree")
                words[(radical.bit_length() - 1, mask >> 16)] = value
            by_vector[vector] = words
    result = []
    for item in screen["physical_to_canonical_screen"]:
        combined: dict[tuple[int, int], tuple[int, int]] = {}
        for key, phase in item.items():
            for word, value in by_vector[int(key)].items():
                old = combined.get(word, (0, 0))
                combined[word] = zadd(old, (value * phase[0], value * phase[1]))
        result.append({word: value for word, value in combined.items() if value != (0, 0)})
    return result


def main() -> None:
    for path, digest in ((SOURCE, SOURCE_SHA), (SCREEN, SCREEN_SHA),
                         (WEYL / "receipt.json", WEYL_SHA), (JOIN, JOIN_SHA)):
        if sha(path) != digest:
            raise AssertionError(f"input drift {path}")
    source = json.loads(SOURCE.read_text())["columns"]
    l = read_l()
    rows, cols = read_join()
    if len(source) != 9 or len(l) != 9:
        raise AssertionError("source/vector dimension")

    def coordinate(target: tuple[int, int, int]) -> tuple[tuple[int, int], dict]:
        physical_a, physical_b, physical_c = target
        active_row, radical_row, radical_col = rows[physical_a], rows[physical_b], cols[physical_c]

        @lru_cache(maxsize=None)
        def active(mask: int, triple: int) -> tuple[int, int]:
            total = (0, 0)
            for input_state, right in cols[44 + triple].items():
                coefficient, output_state = active_word(mask, input_state)
                left = active_row.get(output_state)
                if left is not None and coefficient:
                    total = zadd(total, zscale(zmul(left, right), coefficient))
            return total

        @lru_cache(maxsize=None)
        def radial(gamma: int, a: int, b: int) -> tuple[int, int]:
            total = (0, 0)
            for input_state, right in radical_col.items():
                for output_state, coefficient in radial_w3(gamma, a, b, input_state).items():
                    left = radical_row.get(output_state)
                    if left is not None:
                        total = zadd(total, zscale(zmul(left, right), coefficient))
            return total

        total = (0, 0)
        nonzero_products = 0
        for vector in range(9):
            by_radical: dict[int, list[tuple[int, tuple[int, int]]]] = {}
            for (generator, mask), coefficient in l[vector].items():
                by_radical.setdefault(generator, []).append((mask, coefficient))
            for triple, a, b, source_re, source_im in source[vector]:
                for generator, words in by_radical.items():
                    if generator in (a, b):
                        continue
                    radial_value = radial(generator, a, b)
                    if radial_value == (0, 0):
                        continue
                    for mask, coefficient in words:
                        active_value = active(mask, triple)
                        if active_value != (0, 0):
                            product = zmul(zmul(zmul((source_re, source_im), coefficient),
                                                active_value), radial_value)
                            total = zadd(total, product)
                            nonzero_products += 1
        return total, {"active_cache": active.cache_info().currsize,
                       "radial_cache": radial.cache_info().currsize,
                       "nonzero_products": nonzero_products}

    targets = ((137, 44, 128), (136, 44, 129))
    computed = []
    for target in targets:
        value, stats = coordinate(target)
        computed.append({"target_physical_indices": list(target),
                         "numerator_gaussian": list(value),
                         "denominator": 130 * 192 * 192,
                         "expected_b_coordinate": 48 if target == targets[0] else -48,
                         **stats})
    report = {
        "schema": "direct-splitting-grade14-transverse-leading-scalar-coordinate-v1",
        "passed": True,
        "inputs_sha256": {"source": SOURCE_SHA, "screen": SCREEN_SHA,
                           "weyl": WEYL_SHA, "fock_join": JOIN_SHA},
        "operator": "Y=sum_{i=0}^8 L_Hi(0) X_i in the H orthonormal screen",
        "radical_rule": "Take exterior degree3 of r_gamma times X_i degree2, then quantize W3 at s=1; no N1 contamination",
        "coordinates": computed,
        "boundary": "Two literal three-factor coordinates of a full Spin9-singlet N3 source. Comparison to scalar b and inferred unit retention require independent variance and Fhat leading-row review.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "coordinates": computed,
                      "receipt": str(OUT.relative_to(ROOT))}))


if __name__ == "__main__":
    main()
