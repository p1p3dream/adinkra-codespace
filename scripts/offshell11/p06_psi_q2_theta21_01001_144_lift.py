#!/usr/bin/env python3
"""Lift an individual theta19 01001 copy to the theta21 inert 144 source."""

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

from p06_psi_gamma_traceless_highest import WEIGHTS, source_step


root = Path(__file__).resolve().parents[2]
base = root / "docs/11d-offshell-work/P06"
source = base / "actual-image-psi-q1-theta19-01001-144plus-copy2.bin"
blob = source.read_bytes()
assert blob[:8] == b"P06PSGH1"
n = struct.unpack_from("<I", blob, 8)[0]
assert len(blob) == 12 + 12 * n
state = dict(struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(n))
assert len(state) == n == 12870
L = [((1 << a) | (1 << (31 - a)), -1 if (a & 21).bit_count() & 1 else 1)
     for a in range(16)]
assert all(not source_step(dict(L), root_index, True) for root_index in range(5))


def wedge_l(vector):
    result = defaultdict(int)
    for mask, coefficient in vector.items():
        for pair, factor in L:
            if mask & pair:
                continue
            inversions = sum((mask & ((1 << bit) - 1)).bit_count()
                             for bit in range(32) if pair >> bit & 1)
            result[mask | pair] += coefficient * factor * (-1 if inversions & 1 else 1)
    return {mask: value for mask, value in result.items() if value}


plus = wedge_l(state)
assert plus


def weyl(vector):
    result = {}
    for mask, coefficient in vector.items():
        swapped = ((mask & 0x55555555) << 1) | ((mask & 0xAAAAAAAA) >> 1)
        paired = ((mask & 0x55555555) & ((mask & 0xAAAAAAAA) >> 1)).bit_count()
        odd = (mask & 0xAAAAAAAA).bit_count()
        sign = -1 if (paired + odd) & 1 else 1
        assert swapped not in result
        result[swapped] = sign * coefficient
    return result


minus = weyl(plus)


def check(state, weight):
    assert all(mask.bit_count() == 21 for mask in state)
    assert all(tuple(sum(WEIGHTS[bit][axis] for bit in range(32) if mask >> bit & 1)
                     for axis in range(5)) == weight for mask in state)
    assert all(not source_step(state, root_index, True) for root_index in range(4))
    e4 = lambda vector: source_step(vector, 3, True)
    e5 = lambda vector: source_step(vector, 4, True)
    residual = defaultdict(int)
    for factor, part in zip((1, -2, 1),
                            (e5(e5(e4(state))), e5(e4(e5(state))), e4(e5(e5(state))))):
        for mask, value in part.items():
            residual[mask] += factor * value
    assert not any(residual.values())


check(plus, (3, 1, 1, 1, 1))
check(minus, (3, 1, 1, 1, -1))


def write(chirality, vector):
    payload = bytearray(b"P06PSGH1" + struct.pack("<I", len(vector)))
    for mask, value in sorted(vector.items()):
        payload.extend(struct.pack("<Iq", mask, value))
    path = base / f"actual-image-psi-q2-theta21-01001-144{chirality}.bin"
    path.write_bytes(payload)
    return {"path": str(path.relative_to(root)), "sha256": hashlib.sha256(payload).hexdigest(),
            "support": len(vector), "max_abs": max(map(abs, vector.values())),
            "first_mask_coefficient": list(min(vector.items()))}


report = {
    "schema": "p06-psi-q2-theta21-01001-144-lift-v1",
    "source_q1_copy2_sha256": hashlib.sha256(blob).hexdigest(),
    "highest_q2_seed_sha256": hashlib.sha256((base / "actual-image-psi-q2-theta21-01001-lefschetz-highest.bin").read_bytes()).hexdigest(),
    "L_invariant_raising_checks": 5,
    "D5_raising_checks_per_chirality": 5,
    "source": {"plus": write("plus", plus), "minus": write("minus", minus)},
    "field_normalization": "The nonzero q2 01001 field Hom map is normalized on transverse v1 e0 so its theta21 source is L wedge the individual theta19 copy2 144 highest. The opposite source is +w5 of the plus source because q2 has even momentum degree. This is not L wedge the constrained q1 copy1+4copy2 line, which vanishes.",
    "scope": "Exact theta21 01001 source vectors on transverse 144±. Abstract q2 field projector nonzero is a separate representation check; no M/N or Fhat result.",
}
target = base / "actual-image-psi-q2-theta21-01001-144-lift.json"
target.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
print(hashlib.sha256(target.read_bytes()).hexdigest())
print(json.dumps(report["source"], sort_keys=True))
