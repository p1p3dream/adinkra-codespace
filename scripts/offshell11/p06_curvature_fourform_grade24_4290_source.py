#!/usr/bin/env python3
"""Exact theta28 10002 highest and transverse210 descendant for A330 q2."""
from __future__ import annotations

import hashlib
import itertools
import json
import math
import struct
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from generate_level18_direct_kernels import RAISE, ROOTS, half_groups, highest, weight_basis
from p06_curvature_fourform_typed_unit_gate import exterior_wedge
from p06_curvature_fourform_theta28_scalar_gate import sign
from p06_psi_gamma_traceless_highest import source_step

OUT = ROOT / "docs/11d-offshell-work/P06"
DATA = ROOT / "data/eleven_dimensional_spinor_bridge"
WEIGHT = highest("10002")


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def subtract(left, right, factor):
    output = defaultdict(Fraction, left)
    for key, value in right.items():
        output[key] -= factor * value
    return {key: value for key, value in output.items() if value}


def fifth_raise(state):
    e4 = lambda value: source_step(value, 3, True)
    e5 = lambda value: source_step(value, 4, True)
    return subtract(subtract(e5(e5(e4(state))), e5(e4(e5(state))), 2),
                    e4(e5(e5(state))), -1)


left, right = half_groups(0), half_groups(16)
masks4 = weight_basis(4, WEIGHT, left, right)
assert masks4 == [278, 281, 293, 323, 533, 1043, 4103]
blocks, count = [], 0
for root in range(5):
    raised = tuple(WEIGHT[i] + ROOTS[root][i] for i in range(5))
    basis = weight_basis(4, raised, left, right)
    blocks.append({mask: count + i for i, mask in enumerate(basis)})
    count += len(basis)
rows = [[0] * len(masks4) for _ in range(count)]
for col, mask in enumerate(masks4):
    for root in range(5):
        for lower in range(32):
            upper = RAISE[root][lower]
            if upper < 0 or not (mask >> lower & 1) or mask >> upper & 1:
                continue
            output = mask ^ (1 << lower) ^ (1 << upper)
            lo, hi = sorted((lower, upper))
            interval = ((1 << hi) - 1) ^ ((1 << (lo + 1)) - 1)
            rows[blocks[root][output]][col] += -1 if (mask & interval).bit_count() & 1 else 1
seed4 = dict(zip(masks4, (-3, 1, 1, -1, 1, -1, 1)))
assert count == 7 and all(sum(a * b for a, b in zip(row, seed4.values())) == 0 for row in rows)
assert all(not source_step(seed4, root, True) for root in range(5))
# A six-column minor certifies that the seven-column raising kernel is unique.
assert all(any(row[i] for row in rows) for i in range(6))
rank_basis = []
for row in rows:
    work = [Fraction(x) for x in row]
    for pivot, normalized in rank_basis:
        if work[pivot]:
            factor = work[pivot]
            work = [x - factor * y for x, y in zip(work, normalized)]
    pivot = next((i for i, value in enumerate(work) if value), None)
    if pivot is not None:
        factor = work[pivot]
        rank_basis.append((pivot, [x / factor for x in work]))
        rank_basis.sort()
assert len(rank_basis) == 6

seed = seed4
lefschetz_support = []
for order in range(1, 13):
    next_seed = {}
    for a in range(16):
        pair = (1 << a) | (1 << (31 - a))
        for mask, value in seed.items():
            wedge_sign, output = exterior_wedge(pair, mask)
            if wedge_sign:
                next_seed[output] = next_seed.get(output, 0) + sign(a) * wedge_sign * value
    assert all(value % order == 0 for value in next_seed.values())
    seed = {mask: value // order for mask, value in next_seed.items() if value}
    assert seed and all(not source_step(seed, root, True) for root in range(5))
    lefschetz_support.append(len(seed))
assert lefschetz_support == [84, 462, 1540, 3465, 5544, 6468, 5544, 3465, 1540, 462, 84, 7]
assert all(mask.bit_count() == 28 for mask in seed)
seed_path = DATA / "level28_10002_highest_weight_kernel_v1.sparse"
seed_path.write_bytes(b"P0610028" + struct.pack("<I", len(seed)) +
                      b"".join(struct.pack("<Iq", mask, value) for mask, value in sorted(seed.items())))

# All 360 paths with simple-root lowering counts (1,1,1,1,2) are considered.
# Their weight-space span has rank nine. Its D5 highest kernel is one-dimensional.
paths = []
elimination = []
for word in sorted(set(itertools.permutations((0, 1, 2, 3, 4, 4)))):
    state = seed
    for root in word:
        state = source_step(state, root)
    if not state:
        continue
    work = {key: Fraction(value) for key, value in state.items()}
    for pivot, normalized in elimination:
        if pivot in work:
            work = subtract(work, normalized, work[pivot])
    if work:
        pivot = min(work)
        factor = work[pivot]
        elimination.append((pivot, {key: value / factor for key, value in work.items()}))
        elimination.sort()
        paths.append((word, state))
assert len(paths) == 9
raised_columns = []
for _, state in paths:
    output = {}
    for root in range(4):
        for mask, value in source_step(state, root, True).items():
            output[root, mask] = value
    for mask, value in fifth_raise(state).items():
        output[4, mask] = value
    raised_columns.append(output)
raised_keys = sorted(set().union(*raised_columns))
raised_rows = [[Fraction(column.get(key, 0)) for column in raised_columns] for key in raised_keys]
raised_rank = []
for row in raised_rows:
    work = row
    for pivot, normalized in raised_rank:
        if work[pivot]:
            factor = work[pivot]
            work = [x - factor * y for x, y in zip(work, normalized)]
    pivot = next((i for i, value in enumerate(work) if value), None)
    if pivot is not None:
        factor = work[pivot]
        raised_rank.append((pivot, [x / factor for x in work]))
        raised_rank.sort()
assert len(raised_rank) == 8
coefficients = (1, 4, -4, -3, 3, 2, -2, -1, 1)
assert [word for word, _ in paths] == [
    (0, 1, 2, 3, 4, 4), (0, 1, 2, 4, 3, 4), (0, 1, 2, 4, 4, 3),
    (0, 1, 4, 3, 2, 4), (0, 1, 4, 4, 3, 2), (0, 4, 3, 2, 1, 4),
    (0, 4, 4, 3, 2, 1), (4, 3, 2, 1, 0, 4), (4, 4, 3, 2, 1, 0)]
descendant = defaultdict(int)
for (_, state), factor in zip(paths, coefficients):
    for mask, value in state.items():
        descendant[mask] += factor * value
descendant = {mask: value for mask, value in descendant.items() if value}
assert len(descendant) == 44 and max(map(abs, descendant.values())) == 14
assert all(not source_step(descendant, root, True) for root in range(4))
assert not fifth_raise(descendant)
assert descendant.get(536870907) == -3

# The physical raised four-form is represented contragrediently in the
# source coordinates. The already sealed Z4(A) canary has source weight
# (-2,-2,-2,-2,0), so transport this D5 line by the exact B5 longest
# Weyl element C on all 28 exterior spinor indices before cyclic mapping.
opposite = {}
for mask, value in descendant.items():
    target = int(f"{mask:032b}"[::-1], 2)
    factor = 1  # Reversing 28 wedge labels has even parity.
    for i in range(32):
        if mask >> i & 1:
            factor *= sign(i)
    opposite[target] = factor * value
assert len(opposite) == len(descendant)
assert all(not source_step(opposite, root) for root in range(4))
f4 = lambda state: source_step(state, 3)
f5 = lambda state: source_step(state, 4)
assert not subtract(subtract(f5(f5(f4(opposite))), f5(f4(f5(opposite))), 2),
                    f4(f5(f5(opposite))), -1)

# Source grade four means theta28. The CUDA source adapter performs the
# fixed bit-reversal, metric signs, and degree-four reversal sign. The
# exact cyclic top bridge first complements the literal theta28 mask.
def metric(index):
    return 1 if ((index & 21).bit_count() + index.bit_count()) & 1 else -1


payload = {}
bridge_phase_products = set()
for theta_mask, value in opposite.items():
    input_mask = theta_mask ^ 0xFFFFFFFF
    formal_mask = int(f"{input_mask:032b}"[::-1], 2)
    degree = formal_mask.bit_count()
    assert degree == 4
    bridge_sign = -1 if (sum(i for i in range(32) if formal_mask >> i & 1) +
                         degree * (degree + 1) // 2) & 1 else 1
    for i in range(32):
        if formal_mask >> i & 1:
            bridge_sign *= sign(i)
    adapter_sign = -1 if (degree * (degree - 1) // 2) & 1 else 1
    for i in range(32):
        if input_mask >> i & 1:
            adapter_sign *= metric(i if i < 16 else 31 - i)
    bridge_phase_products.add(bridge_sign * adapter_sign)
    payload[input_mask] = value * bridge_sign * adapter_sign
assert bridge_phase_products == {1}
payload_path = OUT / "actual-image-curvature-fourform-grade24-10002-transverse.bin"
payload_path.write_bytes(b"P06PSGH1" + struct.pack("<I", len(payload)) +
                         b"".join(struct.pack("<Iq", mask, value) for mask, value in sorted(payload.items())))
receipt = {
    "schema": "p06-curvature-fourform-grade24-10002-source-v1",
    "passed": True,
    "source_irrep": "10002 dimension4290 at theta28, formal degree4, q2",
    "theta4_highest_weight_doubled": list(WEIGHT),
    "theta4_basis_columns": len(masks4),
    "theta4_raising_rank": len(rank_basis),
    "theta4_kernel": list(seed4.values()),
    "lefschetz_support_by_power": lefschetz_support,
    "theta28_seed_sha256": sha(seed_path),
    "transverse210_lowering_paths": [[list(word), factor] for (word, _), factor in zip(paths, coefficients)],
    "transverse210_path_rank": len(paths),
    "transverse210_D5_raising_rank": len(raised_rank),
    "transverse210_D5_highest_nullity": len(paths) - len(raised_rank),
    "transverse210_source_support": len(descendant),
    "transverse210_max_abs": max(map(abs, descendant.values())),
    "transverse210_D5_raising_checks": 5,
    "transverse210_canary": [536870907, -3],
    "physical_source_weight": [-2, -2, -2, -2, 0],
    "longest_weyl_transfer": "Each theta spinor index i maps to 31-i with charge sign C_(i,31-i); the 28-label wedge reversal is even. The transported vector is D5 lowest and matches the correctly raised Z4(A) contragredient source weight.",
    "payload_sha256": sha(payload_path),
    "cyclic_bridge": "formal mask=bit_reverse(complement(theta mask)); leading sign=(-1)^(sum formal indices+k(k+1)/2) product_i C_(i,31-i). After the CUDA bit-reversal/metric adapter, all 44 net phase products equal +1.",
    "cyclic_bridge_phase_products": sorted(bridge_phase_products),
    "nonzero_field_projection": "In V tensor Lambda5(V), H(v,B)=v tensor B -(1/6)i(v wedge B) -(1/7)e wedge i_v B. With v=p=z, B=z wedge A and transverse A, its z tensor (z wedge A) coefficient is nonzero, so the unique 10002 Hom channel acts nontrivially on transverse210.",
    "normalization": "The 10002 Hom coefficient is free; the primitive D5 highest descendant fixes an arbitrary exact source scale. Physical relative scale must be solved from source-constraint rows, not inferred from this seed.",
    "scope": "Exact one-copy 10002 seed and transverse210 source. No M/N membership or Fhat claim.",
}
report_path = OUT / "actual-image-curvature-fourform-grade24-10002-source.json"
report_path.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
print(sha(report_path))
