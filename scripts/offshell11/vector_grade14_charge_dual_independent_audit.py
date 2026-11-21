#!/usr/bin/env python3
"""Exact independent charge-dual transport checks for the null grade-14 lane."""

import hashlib
import itertools
import json
import struct
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OUT = ROOT / "results/direct_splitting_grade14_charge_dual_independent_audit_20261031/receipt.json"
GAMMA_SHA = "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b"


def main() -> None:
    blob = GAMMA.read_bytes()
    if hashlib.sha256(blob).hexdigest() != GAMMA_SHA or blob[:8] != b"SQPGATE1":
        raise AssertionError("gamma drift")
    flat = struct.unpack_from("<11264h", blob, 72)
    gamma = [[[flat[1024 * v + 32 * a + b] for b in range(32)] for a in range(32)]
             for v in range(11)]
    charge = [[(-1 if (a & 21).bit_count() & 1 else 1) if b == 31 - a else 0
               for b in range(32)] for a in range(32)]

    def mul(a, b):
        return [[sum(a[i][k] * b[k][j] for k in range(32)) for j in range(32)]
                for i in range(32)]

    bv = mul(charge, gamma[1])
    bw = mul(charge, gamma[6])
    transport = [[bv[a][b] + bw[a][b] for b in range(32)] for a in range(32)]
    if any(sum(v != 0 for v in row) != 1 for row in transport):
        raise AssertionError("not a signed permutation")
    if any(abs(v) > 1 for row in transport for v in row):
        raise AssertionError("nonunit coefficient")
    if any(transport[a][b] for a in range(32) for b in range(32)
           if (a < 16) != (b < 16)):
        raise AssertionError("null halves mix")
    if mul(transport, transport) != [[int(a == b) for b in range(32)]
                                          for a in range(32)]:
        raise AssertionError("not involutive")
    transpose = [list(row) for row in zip(*transport)]
    for label, form in (("v1", bv), ("w1", bw)):
        if mul(mul(transport, form), transpose) != form:
            raise AssertionError(f"{label} Clifford form not preserved")

    screen = [gamma[0]]
    for i in range(2, 6):
        screen.append([[gamma[i][a][b] + gamma[i + 5][a][b]
                        for b in range(32)] for a in range(32)])
        screen.append([[gamma[i][a][b] - gamma[i + 5][a][b]
                        for b in range(32)] for a in range(32)])
    phase = (-1, -1, 1j, -1, 1j, -1, 1j, -1, 1j)
    physical_order = (1, 2, 3, 4, 5, 6, 7, 8, 0)
    physical_screen = [[[phase[i] * v for v in row] for row in screen[i]]
                       for i in physical_order]
    lie_checks = 0
    for r, s in itertools.combinations(range(9), 2):
        sigma = mul(physical_screen[r], physical_screen[s])
        left = mul(transport, [[-sigma[b][a] for b in range(32)]
                               for a in range(32)])
        right = mul(sigma, transport)
        if left != right:
            raise AssertionError(f"charge-dual Lie bridge {(r, s)}")
        lie_checks += 32 * 32
    mutation = [row[:] for row in transport]
    first = next(i for i, value in enumerate(mutation[0]) if value)
    mutation[0][first] = -mutation[0][first]
    if mul(mul(mutation, bv), [list(row) for row in zip(*mutation)]) == bv and \
            mul(mul(mutation, bw), [list(row) for row in zip(*mutation)]) == bw:
        raise AssertionError("single-sign mutation not detected")
    payload = {
        "schema": "degree14-charge-dual-independent-audit-v1",
        "passed": True,
        "gamma_sha256": GAMMA_SHA,
        "definition": "T=C(Gamma_v1+Gamma_w1)",
        "signed_permutation": [[next(b for b, v in enumerate(row) if v),
                                next(v for v in row if v)] for row in transport],
        "null_half_preserved": True,
        "involutive": True,
        "clifford_forms_preserved": ["v1", "w1"],
        "full_lie_entry_checks": lie_checks,
        "single_sign_mutation_detected": True,
        "boundary": "An O-integral Clifford-label automorphism and Spin9 intertwiner. Does not by itself certify scalar contraction or irreducibility.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "receipt": str(OUT.relative_to(ROOT))}))


if __name__ == "__main__":
    main()
