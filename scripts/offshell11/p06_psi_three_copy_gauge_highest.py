#!/usr/bin/env python3
"""Three exact theta17 highest sources for the old gravitino gauge vector."""

from __future__ import annotations

import hashlib
import itertools
import json
import math
import struct
from pathlib import Path

from p06_psi_gamma_traceless_highest import source_step


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/11d-offshell-work/P06"
PRIMITIVE = ROOT / "results/primitive_degree16_scalar_v1/device.json.bin"
GAMMALESS = OUT / "actual-image-psi-10001-gauge-highest.bin"
PRIMITIVE_SHA = "dffe6228c64d5991aaa91e9c84db17c0c90507ef4c9e93580aaffae0209671fb"
GAMMALESS_SHA = "5b90bd101ba74d8c59c9b4d03dcbf35e46943183bfafbf01a419d38296923b96"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    if sha(PRIMITIVE) != PRIMITIVE_SHA or sha(GAMMALESS) != GAMMALESS_SHA:
        raise AssertionError("bound source drift")
    first_blob = GAMMALESS.read_bytes()
    if first_blob[:8] != b"P06PSGH1":
        raise AssertionError("10001 payload magic")
    count = struct.unpack_from("<I", first_blob, 8)[0]
    first = dict(struct.unpack_from("<Iq", first_blob, 12 + 12 * i) for i in range(count))
    if len(first) != count or count != 373686:
        raise AssertionError("10001 payload count")

    blob = PRIMITIVE.read_bytes()
    if blob[:8] != b"OMEGA161":
        raise AssertionError("primitive scalar magic")
    scalar_count = struct.unpack_from("<I", blob, 280)[0]
    if scalar_count != 807980:
        raise AssertionError("primitive scalar source size")
    masks = struct.unpack_from(f"<{scalar_count}I", blob, 284)
    values = struct.unpack_from(f"<{scalar_count}q", blob, 284 + 4 * scalar_count)
    omega_spinor = {mask | 1: value for mask, value in zip(masks, values)
                    if value and not mask & 1}
    if len(omega_spinor) != 373686:
        raise AssertionError("omega spinor support")

    # L is the exact invariant bivector fixed by the theta16 three-form
    # construction. L^8/8! wedges with the highest spinor e_0.
    pair = [(1 << a) | (1 << (31 - a)) for a in range(16)]
    pair_sign = [(-1 if (a & 21).bit_count() & 1 else 1) for a in range(16)]
    lefschetz_spinor = {}
    for subset in itertools.combinations(range(1, 16), 8):
        mask = 1
        coefficient = 1
        for a in subset:
            mask |= pair[a]
            coefficient *= pair_sign[a]
        # The eight pair masks have even degree and are mutually disjoint.
        # Their wedge-order sign is fixed by the lexicographic pair order.
        sign = 1
        prefix = 1
        for a in subset:
            sign *= -1 if sum((pair[a] & ((1 << bit) - 1)).bit_count()
                              for bit in range(32) if prefix >> bit & 1) & 1 else 1
            prefix |= pair[a]
        lefschetz_spinor[mask] = coefficient * sign
    if len(lefschetz_spinor) != 6435:
        raise AssertionError("L8 spinor support")
    if any(source_step(omega_spinor, root, True) or source_step(lefschetz_spinor, root, True)
           for root in range(5)):
        raise AssertionError("theta17 spinor highest property")
    witness = next((mask for mask, value in omega_spinor.items()
                    if value and not lefschetz_spinor.get(mask)), None)
    if witness is None:
        raise AssertionError("two spinor seeds not independent")
    states = [first, omega_spinor, lefschetz_spinor]
    for state in states:
        if any(mask.bit_count() != 17 or not value for mask, value in state.items()):
            raise AssertionError("theta17 source support")
    payload = bytearray(b"P06PS3H1" + struct.pack("<I", len(states)))
    for state in states:
        payload.extend(struct.pack("<I", len(state)))
        for mask, value in sorted(state.items()):
            if not -(1 << 63) <= value < 1 << 63:
                raise AssertionError("coefficient overflow")
            payload.extend(struct.pack("<Iq", mask, value))
    path = OUT / "actual-image-psi-three-copy-gauge-highest.bin"
    path.write_bytes(payload)
    report = {
        "schema": "p06-psi-three-copy-gauge-highest-v1",
        "primitive_scalar_fixture_sha256": PRIMITIVE_SHA,
        "gamma_traceless_fixture_sha256": GAMMALESS_SHA,
        "field_gauge_decomposition": "z tensor epsilon_0 = (2/11) G_10001 + (1/11) T_00001",
        "source_order": ["10001 projected G", "00001 omega16 wedge e0", "00001 L8 wedge e0"],
        "spinor_highest_raising_checks": 10,
        "source_support": [len(state) for state in states],
        "source_max_abs": [max(map(abs, state.values())) for state in states],
        "two_spinor_copy_independence_witness": witness,
        "two_spinor_copy_witness_omega": omega_spinor[witness],
        "two_spinor_copy_witness_lefschetz": 0,
        "payload_sha256": hashlib.sha256(payload).hexdigest(),
        "scope": "Three independent undressed theta17 highest sources before ambient Fhat120; gauge Ward and constrained-source membership separate.",
    }
    (OUT / "actual-image-psi-three-copy-gauge-highest.json").write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "support": report["source_support"],
                      "payload_sha256": report["payload_sha256"]}))


if __name__ == "__main__":
    main()
