#!/usr/bin/env python3
"""Export both theta21 30001 pure-gauge highest sources from an exact PBW recipe."""

from __future__ import annotations

import hashlib
import json
import math
import struct
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from generate_level18_direct_kernels import half_groups, highest, weight_basis
from p06_psi_gamma_traceless_highest import LOOKUP, V, WEIGHTS, source_step

OUT = ROOT / "docs/11d-offshell-work/P06"
RECIPE = OUT / "actual-image-psi-q2-theta21-30001-gauge-pbw.json"
KERNELS = OUT / "actual-image-psi-q2-theta21-30001-kernels.json"
REPORT = OUT / "actual-image-psi-q2-theta21-30001-gauge-sources.json"


def abstract_step(state, root, raising=False):
    result = defaultdict(int)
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
                triple.sort()
                result[(*triple, spinor)] += coefficient * moved[1]
        weight = list(WEIGHTS[spinor])
        weight[root] += 2 if raising else -2
        if root < 4:
            weight[root + 1] += -2 if raising else 2
        next_spinor = LOOKUP.get(tuple(weight))
        if next_spinor is not None:
            result[a, b, c, next_spinor] += coefficient
    return {key: value for key, value in result.items() if value}


def combine(states, factors):
    result = defaultdict(int)
    for state, factor in zip(states, factors):
        for key, value in state.items():
            result[key] += factor * value
    return {key: value for key, value in result.items() if value}


def fifth_d5_raise(state, step):
    e4 = lambda value: step(value, 3, True)
    e5 = lambda value: step(value, 4, True)
    return combine(
        [e5(e5(e4(state))), e5(e4(e5(state))), e4(e5(e5(state)))],
        [1, -2, 1],
    )


def path_image(seed, paths, step):
    remaining = Counter()
    for word, _ in paths:
        for depth in range(1, len(word) + 1):
            remaining[word[:depth]] += 1
    cache = {(): seed}
    result = defaultdict(int)
    maximum_cached_terms = len(seed)
    for word, factor in paths:
        for depth in range(1, len(word) + 1):
            prefix = word[:depth]
            if prefix not in cache:
                cache[prefix] = step(cache[prefix[:-1]], prefix[-1])
        for key, value in cache[word].items():
            result[key] += factor * value
        for depth in range(len(word), 0, -1):
            prefix = word[:depth]
            remaining[prefix] -= 1
            if not remaining[prefix]:
                del cache[prefix]
        maximum_cached_terms = max(maximum_cached_terms, sum(map(len, cache.values())))
    return {key: value for key, value in result.items() if value}, maximum_cached_terms


def opposite_abstract(state):
    result = defaultdict(int)
    for (a, b, c, spinor), value in state.items():
        triple = [a, b, c]
        sign = -1  # The desired vector is -w5 applied to the first chirality.
        for slot, index in enumerate(triple):
            if index in (4, 5, 6):
                triple[slot] = {4: 6, 5: 5, 6: 4}[index]
                sign = -sign
        triple.sort()
        if spinor & 1:
            sign = -sign
        result[*triple, spinor ^ 1] += sign * value
    return {key: value for key, value in result.items() if value}


def opposite_source(state):
    result = {}
    for mask, value in state.items():
        swapped = ((mask & 0x55555555) << 1) | ((mask & 0xAAAAAAAA) >> 1)
        fully_occupied = ((mask & 0x55555555) & ((mask & 0xAAAAAAAA) >> 1)).bit_count()
        odd_occupied = (mask & 0xAAAAAAAA).bit_count()
        sign = -1 if (odd_occupied + fully_occupied + 1) & 1 else 1
        result[swapped] = sign * value
    if len(result) != len(state):
        raise AssertionError("Weyl action collision")
    return result


def write_payload(path, state):
    payload = bytearray(b"P06PSGH1" + struct.pack("<I", len(state)))
    for mask, value in sorted(state.items()):
        if not -(1 << 63) <= value < 1 << 63:
            raise AssertionError("source exceeds signed 64-bit coefficients")
        payload.extend(struct.pack("<Iq", mask, value))
    path.write_bytes(payload)
    return hashlib.sha256(payload).hexdigest()


def main():
    recipe_blob = RECIPE.read_bytes()
    recipe = json.loads(recipe_blob)
    paths = [(tuple(row["word"]), row["coefficient"])
             for row in recipe["paths_left_to_right"]]
    if len(paths) != 31 or recipe["raw_pbw_divisor"] != 96:
        raise AssertionError("abstract PBW recipe drift")
    field_plus, _ = path_image({(0, 0, 0, 0): 1}, paths, abstract_step)
    divisor = math.gcd(*field_plus.values())
    field_plus = {key: value // divisor for key, value in field_plus.items()}
    if divisor != 96 or len(field_plus) != 36 or field_plus.get((5, 5, 5, 0)) != 5:
        raise AssertionError("abstract projector normalization")
    field_minus = opposite_abstract(field_plus)
    if len(field_minus) != 36 or field_minus.get((5, 5, 5, 1)) != 5:
        raise AssertionError("opposite field normalization")
    for field in (field_plus, field_minus):
        if any(abstract_step(field, root, True) for root in range(4)):
            raise AssertionError("abstract D5 highest roots")
        if fifth_d5_raise(field, abstract_step):
            raise AssertionError("abstract D5 fifth highest root")

    source_report = json.loads(KERNELS.read_text())
    left, right = half_groups(0), half_groups(16)
    masks = weight_basis(21, highest("30001"), left, right)
    if len(masks) != 9536:
        raise AssertionError("theta21 highest-weight basis")
    outputs = []
    source_states = {}
    for copy in (1, 2):
        fixture = ROOT / f"data/eleven_dimensional_spinor_bridge/level21_30001_highest_weight_kernel_{copy}.i16le"
        raw = fixture.read_bytes()
        bound = source_report["outputs"][copy - 1]
        if hashlib.sha256(raw).hexdigest() != bound["sha256"] or len(raw) != 2 * len(masks):
            raise AssertionError("theta21 kernel fixture drift")
        coefficients = struct.unpack(f"<{len(masks)}h", raw)
        seed = {mask: value for mask, value in zip(masks, coefficients) if value}
        if any(source_step(seed, root, True) for root in range(5)):
            raise AssertionError("theta21 kernel raising residual")
        plus, maximum_cache = path_image(seed, paths, source_step)
        if not plus or any(mask.bit_count() != 21 for mask in plus):
            raise AssertionError("theta21 gauge source support")
        minus = opposite_source(plus)
        for chirality, source, target_weight in (
            ("plus", plus, (1, 1, 1, 1, 1)),
            ("minus", minus, (1, 1, 1, 1, -1)),
        ):
            if any(source_step(source, root, True) for root in range(4)):
                raise AssertionError("theta21 D5 first four raising roots")
            if fifth_d5_raise(source, source_step):
                raise AssertionError("theta21 D5 fifth raising root")
            if any(tuple(sum(WEIGHTS[i][axis] for i in range(32) if mask >> i & 1)
                         for axis in range(5)) != target_weight for mask in source):
                raise AssertionError("theta21 D5 highest weight")
            path = OUT / f"actual-image-psi-q2-theta21-30001-gauge-{chirality}-copy{copy}.bin"
            digest = write_payload(path, source)
            source_states[(chirality, copy)] = source
            outputs.append({
                "copy": copy, "chirality": chirality,
                "path": str(path.relative_to(ROOT)), "sha256": digest,
                "terms": len(source), "max_abs": max(map(abs, source.values())),
                "coefficient_gcd": math.gcd(*source.values()),
                "maximum_cached_terms": maximum_cache,
            })
    rank_two_witness = {}
    for chirality in ("plus", "minus"):
        first = source_states[chirality, 1]
        second = source_states[chirality, 2]
        witness = next(((mask, value) for mask, value in first.items() if mask not in second), None)
        if witness is None or not second:
            raise AssertionError("theta21 gauge source copy independence")
        rank_two_witness[chirality] = {"mask": witness[0], "copy1": witness[1], "copy2": 0}
    report = {
        "schema": "p06-psi-q2-theta21-30001-gauge-sources-v1",
        "abstract_recipe_sha256": hashlib.sha256(recipe_blob).hexdigest(),
        "field_target_support_each_chirality": 36,
        "field_target_z3_coefficient": 5,
        "projected_pure_gauge_relative_to_field_target": [8, 65],
        "normalization_argument": "The generated 30001 weight-(1,1,1,1,1) space has dimension 35 and its D5-spinor highest kernel is one-dimensional. The primitive PBW vector has z^3 e0 coefficient 5. The monogenic projector on (z dot x)^3 e0 evaluates at x=t z to (64/13)t^3 e0 when z^2=2, so its z^3 coefficient is 8/13 and its ratio to the primitive vector is 8/65.",
        "raw_PBW_source_to_projected_gauge_divisor": 780,
        "opposite_chirality_argument": "The B5 short-root Weyl element sends z to -z and e0 to e1. Equivariance gives Y_minus=-w5 Y_plus. The induced signed permutation of the 32 spinor generators gives the exact theta21 opposite payload without a second PBW solve.",
        "field_to_D_reversal_sign_theta21": 1,
        "output": outputs,
        "rank_two_witness": rank_two_witness,
        "gpu_membership_i64_max_H_for_block222": ((1 << 63) - 1) // (14400 * 222),
        "scope": "Two exact q2 30001 gauge-highest source copies on both Spin10 chiralities. No M/N, Fhat, or Ward conclusion.",
    }
    REPORT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "output": outputs}, sort_keys=True))


if __name__ == "__main__":
    main()
