#!/usr/bin/env python3
"""Exact s1 N2 transfer from the two complete w1 x K16,N2 channels."""

from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import vector_grade14_odd16_n2_probe as raw
import vector_grade14_strict_source_high_row_exact as high
import vector_grade14_strict_source_longitudinal_v1 as longitudinal
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
from vector_grade14_weyl_reduction import weyl

SERIES1 = ROOT / "results/direct_splitting_grade14_physical_series_20261031/payload-s1.json"
SOURCE_THEOREM = ROOT / "docs/constrained-construction-physical-socle-actual-two-constraint-bridge-20260913.md"
CHARACTER = ROOT / "results/direct_splitting_grade14_strict_source_character_20261031/receipt.json"
HIGH_ROW = ROOT / "results/direct_splitting_grade14_strict_source_high_row_20261031/receipt.json"
FHAT_SCALING = ROOT / "docs/degree14-vector-odd16-transfer-independent-audit-20261031.md"
OUT = ROOT / "results/direct_splitting_grade14_strict_w1_n2_s1_20261031/receipt.json"


def w1_operator(t):
    words = defaultdict(int)
    for order, path in ((0, cd.SERIES), (1, SERIES1)):
        payload = json.loads(path.read_text())
        if payload["order_in_s"] != order:
            raise AssertionError("w1 exterior series order")
        for mask, numerator, denominator in payload["columns"][6]["target"]:
            integer = Fraction(130 * numerator, denominator)
            if integer.denominator != 1:
                raise AssertionError("w1 denominator")
            transformed, sign = cd.transform_mask(mask, t)
            for word, extra, coefficient in weyl(transformed):
                degree = order + extra
                radical = word & 0xffff
                k = radical.bit_count()
                if (degree, k) in ((0, 2), (1, 0)):
                    words[(degree, radical, word >> 16)] += int(integer) * sign * coefficient
    words = {key: value for key, value in words.items() if value}
    if not words or any((d, r.bit_count()) not in ((0, 2), (1, 0)) for d, r, _ in words):
        raise AssertionError("w1 first-order PBW support")
    return words


def source_symbol(channel, l, inverse_columns):
    """The s0 transverse product as an exterior N2 symbol at dual column7."""
    by_radical = []
    for vector in range(9):
        groups = {}
        for (gamma, mask), value in l[vector].items():
            groups.setdefault(gamma, []).append((mask, value))
        by_radical.append(groups)

    @lru_cache(maxsize=None)
    def active(physical, mask):
        out = {}
        for state, value in inverse_columns[44 + physical].items():
            step, target = cd.active_word(mask, state)
            if step:
                old = out.get(target, (0, 0))
                out[target] = old[0] + step * value[0], old[1] + step * value[1]
        return tuple((state, value) for state, value in out.items() if value != (0, 0))

    out = {}
    for vector, physical, a, coefficient in channel:
        for gamma, words in by_radical[vector].items():
            if gamma == a:
                continue
            radical = (1 << gamma) | (1 << a)
            wedge_sign = 1 if gamma < a else -1
            for mask, lv in words:
                for state, av in active(physical, mask):
                    key = (state, radical)
                    value = raw.zmul(raw.zmul(coefficient, lv), av)
                    old = out.get(key, (0, 0))
                    out[key] = (old[0] + wedge_sign * value[0],
                                old[1] + wedge_sign * value[1])
    return {key: value for key, value in out.items() if value != (0, 0)}


def evaluate_symbol(symbol, dual_column=7):
    out = {}
    for (state, radical), value in symbol.items():
        a, b = [i for i in range(16) if radical & (1 << i)]
        for target, factor in raw.radial_w2(a, b, dual_column).items():
            key = (state << 8) | target
            old = out.get(key, (0, 0))
            out[key] = (old[0] + factor * value[0], old[1] + factor * value[1])
    return {key: value for key, value in out.items() if value != (0, 0)}


def evaluate_symbol4(symbol, dual_column=7):
    out = {}
    for (state, radical), value in symbol.items():
        if radical.bit_count() != 4:
            raise AssertionError("exterior four evaluation degree")
        for word, _, coefficient in weyl(radical):
            target, factor = dual_column, coefficient
            for generator in range(15, -1, -1):
                if word & (1 << generator):
                    step, target = cd.prime_act(generator, target)
                    factor *= step
            if factor:
                key = (state << 8) | target
                old = out.get(key, (0, 0))
                out[key] = (old[0] + factor * value[0], old[1] + factor * value[1])
    return {key: value for key, value in out.items() if value != (0, 0)}


def pair(a, b):
    return cd.radial_b(a, b)


@lru_cache(maxsize=None)
def normal_one(seq):
    """Normal order a radical word, retaining terms through one s contraction."""
    for i in range(len(seq) - 1):
        if seq[i] >= seq[i + 1]:
            a, b = seq[i:i + 2]
            if a == b:
                return ({}, {seq[:i] + seq[i + 2:]: pair(a, b)})
            changed = seq[:i] + (b, a) + seq[i + 2:]
            z0, z1 = normal_one(changed)
            z0 = {key: -value for key, value in z0.items()}
            z1 = {key: -value for key, value in z1.items()}
            pairing = pair(a, b)
            if pairing:
                removed = seq[:i] + seq[i + 2:]
                low, _ = normal_one(removed)
                for key, value in low.items():
                    z1[key] = z1.get(key, 0) + 2 * pairing * value
            return z0, {key: value for key, value in z1.items() if value}
    return {seq: 1}, {}


@lru_cache(maxsize=None)
def product_degree2(radical_a, radical_b):
    """s1 exterior-N2 part of ordered two-word times Weyl two-symbol."""
    a, b = [i for i in range(16) if radical_a & (1 << i)]
    c, d = [i for i in range(16) if radical_b & (1 << i)]
    zero, one = normal_one((a, b, c, d))
    result = {}
    for seq, value in one.items():
        if len(seq) != 2 or seq[0] == seq[1]:
            continue
        mask = (1 << seq[0]) | (1 << seq[1])
        result[mask] = result.get(mask, 0) + value
    # Convert each normally ordered four-word to exterior Weyl degree four.
    # The degree-one two-word terms in W4 must be subtracted to obtain the
    # genuine exterior degree-two coefficient of the product.
    for seq, value in zero.items():
        if len(seq) != 4 or len(set(seq)) != 4:
            raise AssertionError("unexpected order-zero radical word")
        wedge4 = sum(1 << i for i in seq)
        for word, degree, coefficient in weyl(wedge4):
            if degree == 1 and word.bit_count() == 2:
                result[word] = result.get(word, 0) - value * coefficient
    # Weyl(c,d)=ordered(c,d)-s B(c,d).
    if pair(c, d):
        result[radical_a] = result.get(radical_a, 0) - pair(c, d)
    return tuple((key, value) for key, value in result.items() if value)


def first_order(symbol, operator):
    out = {}
    for (state, source_radical), source_value in symbol.items():
        for (order, operator_radical, active), coefficient in operator.items():
            step, target = longitudinal.active_word(active, state)
            if not step:
                continue
            if order == 1:
                terms = ((source_radical, 1),)
            else:
                terms = product_degree2(operator_radical, source_radical)
            for radical, factor in terms:
                key = (target, radical)
                value = coefficient * step * factor
                old = out.get(key, (0, 0))
                out[key] = (old[0] + value * source_value[0],
                            old[1] + value * source_value[1])
    return {key: value for key, value in out.items() if value != (0, 0)}


def leading_n4(symbol, operator):
    out = {}
    for (state, source_radical), source_value in symbol.items():
        for (order, operator_radical, active), coefficient in operator.items():
            if order or operator_radical & source_radical:
                continue
            step, target = longitudinal.active_word(active, state)
            if not step:
                continue
            a = [i for i in range(16) if operator_radical & (1 << i)]
            b = [i for i in range(16) if source_radical & (1 << i)]
            sign = -1 if sum(i > j for i in a for j in b) & 1 else 1
            key = (target, operator_radical | source_radical)
            old = out.get(key, (0, 0))
            out[key] = (old[0] + sign * step * coefficient * source_value[0],
                        old[1] + sign * step * coefficient * source_value[1])
    return {key: value for key, value in out.items() if value != (0, 0)}


def check_radical_product():
    """Independent Fock test: W2 W2 minus W4 and claimed W2 is scalar."""
    tested = 0
    mutated_detected = False
    pairs = [(0, 1, 14, 15), (0, 2, 13, 15), (1, 4, 11, 14),
             (0, 2, 13, 14)]
    pairs += [(a, a + 1, 15 - a, 14 - a) for a in range(0, 7)]
    for a, b, c, d in pairs:
        left = (1 << a) | (1 << b)
        right = (1 << c) | (1 << d)
        wedge4 = left | right if (left & right) == 0 else 0
        permutation = (a, b, c, d)
        wedge_sign = -1 if sum(permutation[i] > permutation[j]
                               for i in range(4) for j in range(i + 1, 4)) & 1 else 1
        for state in (0, 1, 3, 7, 85, 170, 255):
            lhs = {}
            for mid, value in raw.radial_w2(c, d, state).items():
                for target, factor in raw.radial_w2(a, b, mid).items():
                    lhs[target] = lhs.get(target, 0) + value * factor
            if wedge4:
                for word, _, coefficient in weyl(wedge4):
                    target, factor = state, wedge_sign * coefficient
                    for generator in range(15, -1, -1):
                        if word & (1 << generator):
                            step, target = cd.prime_act(generator, target)
                            factor *= step
                    if factor:
                        lhs[target] = lhs.get(target, 0) - factor
            for mask, value in product_degree2(left, right):
                i, j = [x for x in range(16) if mask & (1 << x)]
                for target, factor in raw.radial_w2(i, j, state).items():
                    lhs[target] = lhs.get(target, 0) - value * factor
            if any(value for target, value in lhs.items() if target != state):
                raise AssertionError("radical W2 x W2 degree-two product sign")
            tested += 1
            if not mutated_detected:
                for mask, value in product_degree2(left, right):
                    i, j = [x for x in range(16) if mask & (1 << x)]
                    if any(target != trial and factor * value
                           for trial in range(256)
                           for target, factor in raw.radial_w2(i, j, trial).items()):
                        mutated_detected = True
                        break
    if not mutated_detected:
        raise AssertionError("radical W2 product mutation control")
    return tested


def main():
    for path, digest in ((cd.GAMMA, cd.GAMMA_SHA), (cd.SOURCE, cd.SOURCE_SHA),
                         (cd.SCREEN, cd.SCREEN_SHA), (cd.WEYL / "receipt.json", cd.WEYL_SHA),
                         (cd.WEYL_CODE, cd.WEYL_CODE_SHA), (cd.SERIES, cd.SERIES_SHA),
                         (cd.JOIN, cd.JOIN_SHA)):
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise AssertionError(f"input drift {path}")
    series_receipt = json.loads((ROOT / "results/direct_splitting_grade14_physical_series_20261031/receipt.json").read_text())
    if hashlib.sha256(SERIES1.read_bytes()).hexdigest() != series_receipt["output_payload_sha256_by_order"]["1"]:
        raise AssertionError("s1 series drift")
    for path, digest in ((SOURCE_THEOREM, "b822d40676463c27d05e462fe134f129dd9c6f316983889f676e2bad0085c00c"),
                         (CHARACTER, "681c2bab15d7663824297b514db637e718f42cd5f739bab20ab82e14e55cd72c"),
                         (HIGH_ROW, "5325434e7b0804e2b4d5a33b467f9660eb05337e4af8a27cb18d452506afdddd"),
                         (FHAT_SCALING, "dc603adbd23410c862a4c1b74ddc94597089c11cdeb2a73d5730d8715306ce13")):
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise AssertionError(f"source theorem or multiplicity drift {path}")
    t = cd.charge_dual()
    l = cd.read_l(t)
    _, inverse = cd.read_join()
    channels = raw.source_channels(t)
    source = [source_symbol(channel, l, inverse) for channel in channels]
    reference = [high.act_channel(channel, 44, l, inverse) for channel in channels]
    if [evaluate_symbol(x) for x in source] != reference:
        raise AssertionError("exterior N2 source does not reproduce original Fock output")
    product_checks = check_radical_product()
    operator = w1_operator(t)
    direct_n2 = [high.project6(evaluate_symbol(first_order(x, operator))) for x in source]
    n4 = [high.project6(evaluate_symbol4(leading_n4(x, operator))) for x in source]
    # Fhat scaling identifies an N4 high vector with s times its N2 high
    # representative. Thus the actual first image coefficient combines both.
    transfer = []
    for direct, elevated in zip(direct_n2, n4):
        combined = {}
        for key in set(direct) | set(elevated):
            z = raw.zadd(direct.get(key, (0, 0)), elevated.get(key, (0, 0)))
            if z != (0, 0):
                combined[key] = z
        transfer.append(combined)
    minor = longitudinal.first_rank_two(transfer)
    lead_a, lead_b = [high.project6(x) for x in reference]
    leading = {}
    for key in set(lead_a) | set(lead_b):
        z = raw.zadd(lead_a.get(key, (0, 0)),
                     tuple(-v for v in lead_b.get(key, (0, 0))))
        if z != (0, 0):
            leading[key] = z
    leading_to_w1 = [longitudinal.first_rank_two((leading, x)) for x in transfer]
    if minor is None or not any(leading_to_w1):
        raise AssertionError("first positive high direction missing")
    result = {
        "schema": "direct-splitting-grade14-strict-w1-N2-s1-first-gate-v1",
        "passed": True,
        "input_symbol_support": [len(x) for x in source],
        "source_Fock_replay_equal": True,
        "source_constraint_membership": "Both maps are Spin9 type16 inside scalar K and hence lie in ker M_sigma intersect ker N_old over O for both branches, by pinned physical-socle source theorem. Their high projections span the two-dimensional high-envelope N2 slice. No claim that they span full K16,N2 is needed.",
        "source_theorem_sha256": "b822d40676463c27d05e462fe134f129dd9c6f316983889f676e2bad0085c00c",
        "source_character_sha256": "681c2bab15d7663824297b514db637e718f42cd5f739bab20ab82e14e55cd72c",
        "high_row_sha256": "5325434e7b0804e2b4d5a33b467f9660eb05337e4af8a27cb18d452506afdddd",
        "Fhat_scaling_note_sha256": "dc603adbd23410c862a4c1b74ddc94597089c11cdeb2a73d5730d8715306ce13",
        "radical_W2_product_Fock_checks": product_checks,
        "radical_W2_product_mutation_detected": True,
        "operator_records": {"s0_radical2": sum(d == 0 for d, _, _ in operator),
                             "s1_radical0": sum(d == 1 for d, _, _ in operator)},
        "s1_direct_N2_high_support": [len(x) for x in direct_n2],
        "s0_N4_high_support": [len(x) for x in n4],
        "s1_Fhat_equivalent_high_support": [len(x) for x in transfer],
        "rank_two_minor": minor,
        "leading_transverse_to_w1_s1_minors": leading_to_w1,
        "high_image_Smith_valuations_over_O": [0, 1],
        "Smith_scope": "High-envelope image lattice after dividing the common Fhat scalar factor. Leading rank1 is exhaustive across vector polarizations and source PBW degrees, and the displayed s1 minor is a unit after removing its one s. No intrinsic radical incoming-map assertion.",
        "boundary": "Only the two w1 x K16,N2 channels through image valuation1, combining direct s1 N2 with s0 N4 via the pinned Fhat scaling identity. The nine transverse x K16,N3 channels, complete source-kernel rows, Smith lattice and incoming radical map remain open.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "source_support": result["input_symbol_support"],
                      "high_support": result["s1_Fhat_equivalent_high_support"],
                      "rank_two": minor is not None, "receipt": str(OUT.relative_to(ROOT))}))


if __name__ == "__main__":
    main()
