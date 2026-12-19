#!/usr/bin/env python3
"""Bounded exact 2-by-3 leading odd-16 gate, first two source channels."""

from __future__ import annotations

import hashlib
import itertools
import json
import struct
import sys
from functools import lru_cache
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd  # noqa: E402

GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OUT = ROOT / "results/direct_splitting_grade14_odd16_n2_probe_20261031/receipt.json"
GAMMA_SHA = "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b"
CHARGE_DUAL_CODE_SHA = "2e5a2df8241b00f6baee5d822bb05af5dd7d77f581a1c2c97f1b5a3e8ea7bde3"


def zadd(x: tuple[int, int], y: tuple[int, int]) -> tuple[int, int]:
    return x[0] + y[0], x[1] + y[1]


def zmul(x: tuple[int, int], y: tuple[int, int]) -> tuple[int, int]:
    return x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0]


def read_gamma_maps() -> tuple[list[list[tuple[int, tuple[int, int]]]],
                               list[tuple[int, int]]]:
    blob = GAMMA.read_bytes()
    if hashlib.sha256(blob).hexdigest() != GAMMA_SHA or blob[:8] != b"SQPGATE1":
        raise AssertionError("gamma drift")
    flat = struct.unpack_from("<11264h", blob, 72)
    gamma = [[[flat[1024 * v + 32 * a + b] for b in range(32)] for a in range(32)]
             for v in range(11)]
    rows = []
    for q in range(2, 6):
        rows.append({q: (-1, 0), q + 5: (-1, 0)})
        rows.append({q: (0, 1), q + 5: (0, -1)})
    rows.append({0: (-1, 0)})
    maps = []
    for item in rows:
        table = []
        for column in range(16):
            entries = []
            for row in range(16):
                value = (0, 0)
                for vector, phase in item.items():
                    value = zadd(value, (phase[0] * gamma[vector][row][column],
                                         phase[1] * gamma[vector][row][column]))
                if value != (0, 0):
                    entries.append((row, value))
            if len(entries) != 1:
                raise AssertionError("H transverse gamma is not monomial on radical half")
            table.append(entries[0])
        maps.append(table)
    c = [[0] * 32 for _ in range(32)]
    for a in range(32):
        c[a][31-a] = -1 if (a & 21).bit_count() & 1 else 1
    h = [[sum(c[a][k] * gamma[6][k][b] for k in range(32))
          for b in range(16)] for a in range(16)]
    hmap = []
    for column in range(16):
        entries = [(row, h[row][column]) for row in range(16) if h[row][column]]
        if len(entries) != 1 or abs(entries[0][1]) != 1:
            raise AssertionError("radical spinor metric not signed monomial")
        hmap.append(entries[0])
    return maps, hmap


def source_channels(t: list[tuple[int, int]], alpha: int = 0
                    ) -> list[list[tuple[int, int, int, tuple[int, int]]]]:
    gamma, h = read_gamma_maps()
    triples = list(itertools.combinations(range(9), 3))

    def gamma_word(word: tuple[int, ...]) -> tuple[int, tuple[int, int]]:
        state, coefficient = alpha, (1, 0)
        for i in reversed(word):
            state, value = gamma[i][state]
            coefficient = zmul(coefficient, value)
        state, sign = h[state]
        return state, (coefficient[0] * sign, coefficient[1] * sign)

    channels = [[], []]
    for vector in range(9):
        for triple_index, (a, b, c) in enumerate(triples):
            if vector not in (a, b, c):
                spin, value = gamma_word((vector, a, b, c))
                after, sign = t[spin]
                channels[0].append((vector, triple_index, after,
                                    (sign * value[0], sign * value[1])))
            else:
                if vector == a:
                    word, factor = (b, c), 1
                elif vector == b:
                    word, factor = (a, c), -1
                else:
                    word, factor = (a, b), 1
                spin, value = gamma_word(word)
                after, sign = t[spin]
                channels[1].append((vector, triple_index, after,
                                    (factor * sign * value[0], factor * sign * value[1])))
    if [len(x) for x in channels] != [504, 252]:
        raise AssertionError("source channel support")
    return channels


def radial_w2(gamma: int, a: int, state: int) -> dict[int, int]:
    if gamma == a:
        return {}
    first, intermediate = cd.prime_act(a, state)
    second, output = cd.prime_act(gamma, intermediate)
    result = {}
    if first * second:
        result[output] = first * second
    pairing = cd.radial_b(gamma, a)
    if pairing:
        result[state] = result.get(state, 0) - pairing
    return {key: value for key, value in result.items() if value}


def check_source_covariance() -> int:
    """All 36 generators, 16 target spinors, both explicit source maps."""
    gamma, _ = read_gamma_maps()
    identity = [(i, 1) for i in range(32)]
    triples = list(itertools.combinations(range(9), 3))
    triple_index = {triple: index for index, triple in enumerate(triples)}
    all_sources = [source_channels(identity, alpha) for alpha in range(16)]
    checks = 0

    def put(out: dict, key: tuple[int, int, int], value: tuple[int, int]) -> None:
        out[key] = zadd(out.get(key, (0, 0)), value)

    for r, k in itertools.combinations(range(9), 2):
        sigma2 = []
        for alpha in range(16):
            middle, first = gamma[k][alpha]
            target, second = gamma[r][middle]
            sigma2.append((target, zmul(second, first)))
        dual2 = [None] * 16
        for column, (row, value) in enumerate(sigma2):
            dual2[row] = (column, (-value[0], -value[1]))
        if any(item is None for item in dual2):
            raise AssertionError("spinor dual action is not invertible")
        for alpha in range(16):
            target_alpha, spin_coefficient = sigma2[alpha]
            for channel in range(2):
                lhs: dict[tuple[int, int, int], tuple[int, int]] = {}
                rhs: dict[tuple[int, int, int], tuple[int, int]] = {}
                for vector, triple, spin, coefficient in all_sources[alpha][channel]:
                    if vector == r:
                        put(lhs, (k, triple, spin), (-2 * coefficient[0], -2 * coefficient[1]))
                    if vector == k:
                        put(lhs, (r, triple, spin), (2 * coefficient[0], 2 * coefficient[1]))
                    for slot, old in enumerate(triples[triple]):
                        if old not in (r, k):
                            continue
                        changed = list(triples[triple])
                        changed[slot] = k if old == r else r
                        if len(set(changed)) != 3:
                            continue
                        sign = -2 if old == r else 2
                        if sum(changed[a] > changed[b] for a in range(3)
                               for b in range(a + 1, 3)) & 1:
                            sign = -sign
                        put(lhs, (vector, triple_index[tuple(sorted(changed))], spin),
                            (sign * coefficient[0], sign * coefficient[1]))
                    new_spin, dual_coefficient = dual2[spin]
                    put(lhs, (vector, triple, new_spin), zmul(coefficient, dual_coefficient))
                for vector, triple, spin, coefficient in all_sources[target_alpha][channel]:
                    put(rhs, (vector, triple, spin), zmul(spin_coefficient, coefficient))
                lhs = {key: value for key, value in lhs.items() if value != (0, 0)}
                rhs = {key: value for key, value in rhs.items() if value != (0, 0)}
                checks += len(set(lhs) | set(rhs))
                if lhs != rhs:
                    raise AssertionError(f"source Spin9 intertwiner {r},{k},{alpha},{channel}")
    return checks


def rank2(vectors: list[tuple[tuple[int, int], tuple[int, int]]]) -> tuple[int, int, tuple[int, int]] | None:
    # A nonzero Gaussian determinant is an exact rank-two witness.
    for i, x in enumerate(vectors):
        for j in range(i + 1, len(vectors)):
            y = vectors[j]
            det = zadd(zmul(x[0], y[1]), tuple(-v for v in zmul(x[1], y[0])))
            if det != (0, 0):
                return i, j, det
    return None


def main() -> None:
    if hashlib.sha256(Path(cd.__file__).read_bytes()).hexdigest() != CHARGE_DUAL_CODE_SHA:
        raise AssertionError("imported charge-dual evaluator drift")
    for path, digest in ((GAMMA, GAMMA_SHA), (cd.SOURCE, cd.SOURCE_SHA),
                         (cd.SCREEN, cd.SCREEN_SHA), (cd.WEYL / "receipt.json", cd.WEYL_SHA),
                         (cd.WEYL_CODE, cd.WEYL_CODE_SHA), (cd.SERIES, cd.SERIES_SHA),
                         (cd.JOIN, cd.JOIN_SHA)):
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise AssertionError(f"input drift {path}")
    covariance_checks = check_source_covariance()
    t = cd.charge_dual()
    l = cd.read_l(t)
    source = source_channels(t)
    _, inverse_columns = cd.read_join()
    by_radical = []
    for vector in range(9):
        groups = {}
        for (gamma, mask), coefficient in l[vector].items():
            groups.setdefault(gamma, []).append((mask, coefficient))
        by_radical.append(groups)

    @lru_cache(maxsize=None)
    def active(mask: int, triple: int, target: int) -> tuple[int, int]:
        value = (0, 0)
        for input_state, coefficient in inverse_columns[44 + triple].items():
            step, output = cd.active_word(mask, input_state)
            if step and output == target:
                value = zadd(value, (step * coefficient[0], step * coefficient[1]))
        return value

    @lru_cache(maxsize=None)
    def radial(gamma: int, a: int, target: int, input_state: int) -> int:
        return radial_w2(gamma, a, input_state).get(target, 0)

    def coordinate(target: tuple[int, int, int]) -> tuple[tuple[int, int], tuple[int, int]]:
        active_target, radical_target, radical_input = target
        result = [(0, 0), (0, 0)]
        for channel in range(2):
            for vector, triple, a, source_coefficient in source[channel]:
                for gamma, words in by_radical[vector].items():
                    factor = radial(gamma, a, radical_target, radical_input)
                    if not factor:
                        continue
                    for mask, coefficient in words:
                        matrix = active(mask, triple, active_target)
                        if matrix != (0, 0):
                            term = zmul(zmul(source_coefficient, coefficient), matrix)
                            result[channel] = zadd(result[channel],
                                                   (factor * term[0], factor * term[1]))
        return result[0], result[1]

    # Generate candidate output coordinates from literal nonzero paths,
    # then evaluate their FULL sums.  No candidate-term value is promoted.
    candidates = []
    seen = set()
    for channel in range(2):
        for vector, triple, a, _ in source[channel][:80]:
            for gamma, words in by_radical[vector].items():
                if gamma == a:
                    continue
                for mask, _ in words[:10]:
                    for input_state, _ in inverse_columns[44 + triple].items():
                        step, output = cd.active_word(mask, input_state)
                        if not step:
                            continue
                        for radical_input in range(16):
                            for radical_output in radial_w2(gamma, a, radical_input):
                                key = (output, radical_output, radical_input)
                                if key not in seen:
                                    seen.add(key)
                                    candidates.append(key)
                        if len(candidates) >= 200:
                            break
                    if len(candidates) >= 200:
                        break
                if len(candidates) >= 200:
                    break
            if len(candidates) >= 200:
                break
        if len(candidates) >= 200:
            break
    values = []
    nonzero = []
    for target in candidates:
        pair = coordinate(target)
        if pair[0] != (0, 0) or pair[1] != (0, 0):
            values.append(pair)
            nonzero.append(target)
        if len(values) >= 12 and rank2(values) is not None:
            break
    witness = rank2(values)
    if witness is None or covariance_checks != 435456:
        raise AssertionError("rank-two or exact covariance certificate failed")
    report = {
        "schema": "direct-splitting-grade14-odd16-N2-first-two-source-probe-v1",
        "passed": True,
        "imported_charge_dual_evaluator_sha256": CHARGE_DUAL_CODE_SHA,
        "source_channel_support": [len(x) for x in source],
        "exact_source_lie_coordinate_checks": covariance_checks,
        "target_multiplicity_bound": 2,
        "transverse_source_multiplicity_bound": 3,
        "tested_candidate_coordinates": len(candidates),
        "evaluated_nonzero_coordinates": len(nonzero),
        "coordinates": [{"fock_three_factor": list(target),
                         "channel_gamma4_numerator": list(pair[0]),
                         "channel_delta_gamma2_numerator": list(pair[1])}
                        for target, pair in zip(nonzero, values)],
        "common_denominator": 130 * 192,
        "rank_two_witness_indices": None if witness is None else [witness[0], witness[1]],
        "rank_two_witness_gaussian_determinant": list(witness[2]),
        "boundary": "First two explicit transverse source spinor channels and their s0 target N2 action. This rank is in the full N2 space, NOT the q-squared-36 high envelope. Projected rank, intrinsic odd16 Smith lattice, and incoming map remain open.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "nonzero": len(nonzero), "rank_two": witness is not None,
                      "receipt": str(OUT.relative_to(ROOT))}))


if __name__ == "__main__":
    main()
