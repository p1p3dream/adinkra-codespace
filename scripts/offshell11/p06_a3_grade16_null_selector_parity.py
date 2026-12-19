#!/usr/bin/env python3
"""Exact null-frame parity gate for the saved homogeneous A3 bridge."""

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

from p06_psi_gamma_traceless_highest import WEIGHTS, source_step


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
SEED16 = BASE / "actual-image-a3-transverse-highest-two-copy.bin"
SEED18 = ROOT / "data/eleven_dimensional_spinor_bridge/level18_00010_highest_weight_kernel_1.i16le"
BRIDGE = BASE / "actual-image-a3-homogeneous-constrained-bridge-20261031.md"
PARITY = ROOT / "docs/constrained-construction-intrinsic-socle-graviton-retention-audit-20260913.md"
SELECTOR = ROOT / "docs/constrained-construction-global-superspin-selector-theorem-v2-20260913.md"
inputs = [SEED16, SEED18, BRIDGE, PARITY, SELECTOR]
assert hashlib.sha256(SEED16.read_bytes()).hexdigest() == "76ba1377526add35443c97be88a08ca803b402d76609dbe58f0583e2e430c747"
assert hashlib.sha256(SEED18.read_bytes()).hexdigest() == "0f44032a1a0b21effcfa7de72e00b79892dbbbbb80fdda16cc431db5d1ccfa90"


def read_two(payload):
    assert payload[:8] == b"P06A3GH1" and struct.unpack_from("<I", payload, 8)[0] == 2
    offset = 12
    out = []
    for _ in range(2):
        count = struct.unpack_from("<I", payload, offset)[0]
        offset += 4
        out.append(dict(struct.unpack_from("<Iq", payload, offset + 12 * i) for i in range(count)))
        offset += 12 * count
    assert offset == len(payload)
    return out


def weight(mask):
    return tuple(sum(WEIGHTS[i][a] for i in range(32) if mask >> i & 1) for a in range(5))


# F3, F2, F1 sends v1^v2^v3 to v2^v3^v4 with coefficient +1.
J = []
for state in read_two(SEED16.read_bytes()):
    for root in (2, 1, 0):
        state = source_step(state, root)
    assert state and all(not source_step(state, root, True) for root in range(1, 5))
    assert all(mask.bit_count() == 16 and weight(mask) == (0, 2, 2, 2, 0)
               and (mask & 65535).bit_count() == 8 for mask in state)
    J.append(state)
J_combined = defaultdict(int)
for factor, state in zip((-5, -20), J):
    for mask, coefficient in state.items():
        J_combined[mask] += factor * coefficient
J_combined = {mask: coefficient for mask, coefficient in J_combined.items() if coefficient}
assert J_combined

# The q1 term is -14 times K1(v1^v2^v3^v4), the saved level18
# four-form highest. Reconstruct the canonical weight-mask order.
target = (2, 2, 2, 2, 0)
half = []
for start in (0, 16):
    hweights = [WEIGHTS[start + i] for i in range(16)]
    table = [(0, 0, 0, 0, 0)] * 65536
    for mask in range(1, 65536):
        bit = (mask & -mask).bit_length() - 1
        previous = table[mask & (mask - 1)]
        table[mask] = tuple(previous[a] + hweights[bit][a] for a in range(5))
    half.append(table)
right = defaultdict(list)
for mask, w in enumerate(half[1]):
    right[mask.bit_count(), w].append(mask)
masks = []
for left, w in enumerate(half[0]):
    need = tuple(target[a] - w[a] for a in range(5))
    masks.extend(left | (r << 16) for r in right.get((18 - left.bit_count(), need), ()))
masks.sort()
assert len(masks) == 280014
raw18 = SEED18.read_bytes()
assert len(raw18) == 2 * len(masks)
coefficients = struct.unpack(f"<{len(masks)}h", raw18)
K1 = {mask: coefficient for mask, coefficient in zip(masks, coefficients) if coefficient}
assert len(K1) == 158013
assert all(mask.bit_count() == 18 and weight(mask) == target
           and (mask & 65535).bit_count() == 10 and (mask >> 16).bit_count() == 8
           for mask in K1)
assert (18 + 2) // 2 == 10 and (18 - 2) // 2 == 8

report = {
    "schema": "p06-a3-grade16-null-selector-parity-v1",
    "passed": True,
    "null_momentum": "p=v1",
    "transverse_input": "A=v2 wedge v3 wedge v4, Spin9 physical 84 highest",
    "source_lift": "S1=-5 J1-20 J2+14 F1, F1=-K1(p wedge A)",
    "theta16_copy_support": [len(state) for state in J],
    "theta16_combined_support": len(J_combined),
    "theta16_weight": [0, 2, 2, 2, 0],
    "theta16_occupancy": [8, 8],
    "theta18_fourform_support": len(K1),
    "theta18_fourform_weight": list(target),
    "theta18_occupancy": [10, 8],
    "constant_null_radical_degree": [8, 8],
    "deformation_q1_s1_radical_degree": 6,
    "pbw_degree_convention": "The exact cyclic bridge has formal mask I=bit_reverse(complement(theta mask)). Formal radical E=im Gamma(v1) is the first half, so PBW N is 16 minus second-half theta occupancy. The q1 constant seed has theta occupancy (10,8), hence N=8; its opposite-null p(s) coefficient has occupancy (8,10), hence N=6. Both remain even.",
    "radical_parity_of_intrinsic_image": "even",
    "radical_parity_of_selected_physical_socle": "odd",
    "selector_verdict": "Any nonzero intrinsic image class of this unchanged A3 highest has even radical parity and cannot lie in the selected physical 84; a zero class also fails retention.",
    "intrinsic_s_adic_valuation": "not determined by this parity gate; no pointwise Fhat specialization is used as a proxy",
    "input_sha256": {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest() for path in inputs},
    "scope": "One exact transverse 84 highest and the homogeneous q0+q1 A3 lift, with the sealed intrinsic parity theorem. Excludes physical84 retention by this unchanged lift at the generic-null fiber. Does not exclude a changed grade, compensator, parent, or equation route, and does not compute a Smith valuation.",
}
target_path = BASE / "actual-image-a3-grade16-null-selector-parity.json"
target_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
print(hashlib.sha256(target_path.read_bytes()).hexdigest())
