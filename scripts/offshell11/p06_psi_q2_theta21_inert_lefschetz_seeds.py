#!/usr/bin/env python3
"""Construct complete theta21 01001 and 11001 highest bases by Lefschetz lift."""

import hashlib
import json
import struct
import sys
from collections import defaultdict
from pathlib import Path

from p06_psi_gamma_traceless_highest import WEIGHTS, source_step


root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root / "scripts"))
base = root / "docs/11d-offshell-work/P06"
archive = root / "data/eleven_dimensional_spinor_bridge"
L = [((1 << a) | (1 << (31 - a)), -1 if (a & 21).bit_count() & 1 else 1)
     for a in range(16)]
assert all(not source_step(dict(L), root_index, True) for root_index in range(5))


def wedge_l(state):
    output = defaultdict(int)
    for mask, coefficient in state.items():
        for pair, factor in L:
            if mask & pair:
                continue
            inversions = sum((mask & ((1 << bit) - 1)).bit_count()
                             for bit in range(32) if pair >> bit & 1)
            output[mask | pair] += coefficient * factor * (-1 if inversions & 1 else 1)
    return {mask: value for mask, value in output.items() if value}


def write(name, state):
    payload = bytearray(b"P06PSGH1" + struct.pack("<I", len(state)))
    for mask, value in sorted(state.items()):
        assert -(1 << 63) <= value < (1 << 63)
        payload.extend(struct.pack("<Iq", mask, value))
    target = base / f"actual-image-psi-q2-theta21-{name}-lefschetz-highest.bin"
    target.write_bytes(payload)
    return {"path": str(target.relative_to(root)), "sha256": hashlib.sha256(payload).hexdigest(),
            "support": len(state), "max_abs": max(map(abs, state.values()))}


def check_highest(state, degree, target_weight):
    assert state and all(mask.bit_count() == degree for mask in state)
    assert all(tuple(sum(WEIGHTS[index][axis] for index in range(32) if mask >> index & 1)
                     for axis in range(5)) == target_weight for mask in state)
    assert all(not source_step(state, root_index, True) for root_index in range(5))


source19 = base / "actual-image-psi-q1-theta19-01001-two-seeds.bin"
blob19 = source19.read_bytes()
assert blob19[:8] == b"P06PS191" and struct.unpack_from("<I", blob19, 8)[0] == 2
position = 12
copies19 = []
for _ in range(2):
    n = struct.unpack_from("<I", blob19, position)[0]
    position += 4
    copies19.append(dict(struct.unpack_from("<Iq", blob19, position + 12 * i) for i in range(n)))
    position += 12 * n
assert position == len(blob19)
lift01001 = [wedge_l(state) for state in copies19]
assert len(lift01001[0]) == len(lift01001[1]) == 2860
assert all(lift01001[0].get(mask, 0) == -4 * lift01001[1].get(mask, 0)
           for mask in lift01001[0].keys() | lift01001[1].keys())
check_highest(lift01001[1], 21, (3, 3, 1, 1, 1))
output01001 = write("01001", lift01001[1])

from generate_level18_direct_kernels import half_groups, highest, weight_basis

left, right = half_groups(0), half_groups(16)
masks17 = weight_basis(17, highest("11001"), left, right)
assert len(masks17) == 104875
source11001 = []
source_hashes = []
for copy in (1, 2, 3):
    path = archive / f"level17_11001_highest_weight_kernel_{copy}.i16le"
    raw = path.read_bytes()
    assert len(raw) == 2 * len(masks17)
    coefficients = struct.unpack(f"<{len(masks17)}h", raw)
    source = {mask: value for mask, value in zip(masks17, coefficients) if value}
    check_highest(source, 17, (5, 3, 1, 1, 1))
    doubled = wedge_l(wedge_l(source))
    assert all(value % 2 == 0 for value in doubled.values())
    lifted = {mask: value // 2 for mask, value in doubled.items()}
    check_highest(lifted, 21, (5, 3, 1, 1, 1))
    source11001.append(lifted)
    source_hashes.append(hashlib.sha256(raw).hexdigest())
assert [len(state) for state in source11001] == [4455, 24461, 24461]
unique_first = next(mask for mask in source11001[0] if mask not in source11001[1])
unique_second = next(mask for mask in source11001[1] if mask not in source11001[0])
minor = source11001[0][unique_first] * source11001[1][unique_second]
assert minor != 0
output11001 = [write(f"11001-copy{copy}", state)
               for copy, state in enumerate(source11001[:2], 1)]

report = {
    "schema": "p06-psi-q2-theta21-inert-lefschetz-seeds-v1",
    "passed": True,
    "L_raising_checks": 5,
    "theta19_01001_source_sha256": hashlib.sha256(blob19).hexdigest(),
    "theta21_01001_output": output01001,
    "theta21_01001_relation": "L wedge theta19 copy1 = -4 times L wedge theta19 copy2 on every mask",
    "theta21_01001_structural_canary": "L wedge (theta19 copy1 + 4 copy2) = 0",
    "theta17_11001_source_sha256": source_hashes,
    "theta21_11001_output": output11001,
    "theta21_11001_third_support": len(source11001[2]),
    "theta21_11001_rank_two_witness": {
        "mask_first_only": unique_first,
        "copy1_value": source11001[0][unique_first],
        "mask_second_only": unique_second,
        "copy2_value": source11001[1][unique_second],
        "exact_minor": minor,
    },
    "theta21_character_multiplicities": {"01001": 1, "11001": 2},
    "theta21_raising_checks": 5 * 4,
    "theta17_11001_raising_checks": 5 * 3,
    "scope": "Complete exact theta21 01001 and 11001 highest seed bases by invariant L and L^2/2 lifts, conditional only on the saved character multiplicities. No q2 field Clebsch or source membership claim.",
}
target = base / "actual-image-psi-q2-theta21-inert-lefschetz-seeds.json"
target.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
print(hashlib.sha256(target.read_bytes()).hexdigest())
print(json.dumps({"01001": output01001, "11001": output11001}, sort_keys=True))
