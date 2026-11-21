#!/usr/bin/env python3
"""Canonical symmetric-traceless 44 source channel for the strict vector parent."""

from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path
import struct
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import vector_grade14_odd16_n2_probe as raw
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
import vector_grade14_strict_source_q_screen as q

REPS = ROOT / "results/physical_null_graviton_arrow_v1/device_report.json.bin"
REPS_SHA = "b1d12e54191faa0c362d991ee6c985a5a30cd6d07c8dc99671567452957b3378"
OUT = ROOT / "results/direct_splitting_grade14_strict_source_44_20261031/receipt.json"


def physical_pairs():
    blob = REPS.read_bytes()
    if hashlib.sha256(blob).hexdigest() != REPS_SHA or blob[:8] != b"NULLQH01":
        raise AssertionError("physical44 source drift")
    rows = struct.unpack_from("<149248i", blob, 2120)
    pairs = [(i, i) for i in range(8)] + list(itertools.combinations(range(9), 2))
    if len(pairs) != 44:
        raise AssertionError("physical44 pair count")
    for k, (i, j) in enumerate(pairs):
        for a in range(9):
            for b in range(a, 9):
                rr, cc = a + 2, b + 2
                sym = rr * 11 - rr * (rr - 1) // 2 + cc - rr
                actual = rows[sym * 256 + k]
                expected = ((a == i and b == j) - (k < 8 and a == 8 and b == 8))
                if actual != expected:
                    raise AssertionError(f"physical44 tensor embedding {k},{a},{b}")
    return pairs


def channel(alpha: int, t):
    gamma, h = raw.read_gamma_maps()
    pairs = physical_pairs()
    words = []
    for i in range(9):
        state, coefficient = gamma[i][alpha]
        state, sign = h[state]
        mapped, sign2 = t[state]
        words.append((mapped, (coefficient[0] * sign * sign2,
                               coefficient[1] * sign * sign2)))
    columns = []
    for vector in range(9):
        for physical, (i, j) in enumerate(pairs):
            terms = []
            if i == j:
                if vector == i:
                    terms.append((i, 18))
                terms.append((vector, -2))
            else:
                if vector == i:
                    terms.append((j, 9))
                if vector == j:
                    terms.append((i, 9))
            for a, factor in terms:
                spin, coeff = words[a]
                columns.append((vector, physical, spin,
                                (factor * coeff[0], factor * coeff[1])))
    return columns


def expanded(alpha: int, t):
    pairs = physical_pairs()
    out = {}

    def put(key, value):
        out[key] = raw.zadd(out.get(key, (0, 0)), value)

    for vector, physical, spin, coeff in channel(alpha, t):
        i, j = pairs[physical]
        put((vector, i, j, spin), coeff)
        if i != j:
            put((vector, j, i, spin), coeff)
        elif physical < 8:
            put((vector, 8, 8, spin), (-coeff[0], -coeff[1]))
    return {key: value for key, value in out.items() if value != (0, 0)}


def source_component(columns, vector, dual_column, inverse_columns):
    out = {}
    for v, physical, a, coefficient in columns:
        if v != vector:
            continue
        step, radical = cd.prime_act(a, dual_column)
        if not step:
            continue
        c = q.scalar(coefficient)
        for fock, physical_coeff in inverse_columns[physical].items():
            if fock.bit_count() & 1:
                raise AssertionError("44 active parity")
            key = (fock << 8) | radical
            value = (out.get(key, 0) + c * step * q.scalar(physical_coeff)) % q.P
            if value:
                out[key] = value
            elif key in out:
                del out[key]
    return out


def covariance_checks(t):
    gamma, _ = raw.read_gamma_maps()
    # Use the original derivative-label dual action before T, then transport
    # it to the Fock labels in which expanded() is written.
    original = [expanded(alpha, [(i, 1) for i in range(32)]) for alpha in range(16)]
    checks = 0

    def put(out, key, value):
        out[key] = raw.zadd(out.get(key, (0, 0)), value)

    for r, k in itertools.combinations(range(9), 2):
        sigma = []
        for alpha in range(16):
            mid, first = gamma[k][alpha]
            target, second = gamma[r][mid]
            sigma.append((target, raw.zmul(second, first)))
        dual = [None] * 16
        for column, (row, coefficient) in enumerate(sigma):
            dual[row] = (column, (-coefficient[0], -coefficient[1]))
        if any(x is None for x in dual):
            raise AssertionError("44 spinor dual action")
        for alpha in range(16):
            target_alpha, factor = sigma[alpha]
            lhs = {}
            rhs = {}
            for (vector, i, j, spin), value in original[alpha].items():
                for slot, old in enumerate((vector, i, j)):
                    if old not in (r, k):
                        continue
                    updated = [vector, i, j]
                    updated[slot] = k if old == r else r
                    scale = -2 if old == r else 2
                    put(lhs, (*updated, spin), (scale * value[0], scale * value[1]))
                next_spin, coefficient = dual[spin]
                put(lhs, (vector, i, j, next_spin), raw.zmul(value, coefficient))
            for key, value in original[target_alpha].items():
                put(rhs, key, raw.zmul(factor, value))
            lhs = {key: value for key, value in lhs.items() if value != (0, 0)}
            rhs = {key: value for key, value in rhs.items() if value != (0, 0)}
            checks += len(set(lhs) | set(rhs))
            if lhs != rhs:
                raise AssertionError(f"44 source covariance {r},{k},{alpha}")
    return checks


def main():
    pairs = physical_pairs()
    t = cd.charge_dual()
    all_channels = [channel(alpha, t) for alpha in range(16)]
    lie_checks = covariance_checks(t)
    for alpha, columns in enumerate(all_channels):
        for vector in range(9):
            diag = {}
            for v, physical, spin, coeff in columns:
                if v != vector or physical >= 8:
                    continue
                diag[physical] = (spin, coeff)
            if len(diag) != 8:
                raise AssertionError("44 diagonal source support")
            trace = {}
            for i in range(8):
                spin, coeff = diag[i]
                trace[spin] = raw.zadd(trace.get(spin, (0, 0)), coeff)
            # The omitted (8,8) tensor entry is minus the sum of the eight
            # displayed diagonal coordinates, so the full matrix is traceless.
            if any(value == (0, 0) for value in trace.values()):
                raise AssertionError("unexpected diagonal cancellation")
    receipt = {
        "schema": "direct-splitting-grade14-strict-source-44-channel-v1",
        "passed": True,
        "physical44_basis": "8 diagonal differences e_ii-e_88, then 36 off-diagonal symmetric pairs",
        "physical44_embedding_checks": 44 * 45,
        "source_spinor_columns": 16,
        "source_columns_alpha0": len(all_channels[0]),
        "exact_lie_coordinate_checks": lie_checks,
        "integer_scale": 9,
        "boundary": "Explicit Spin9-covariant symmetric-traceless source formula and pinned physical44 basis. Constraint residuals and L-output rank not yet tested.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "alpha0_support": len(all_channels[0]),
                      "receipt": str(OUT.relative_to(ROOT))}))


if __name__ == "__main__":
    main()
