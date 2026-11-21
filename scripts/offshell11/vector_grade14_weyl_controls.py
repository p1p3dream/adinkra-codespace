#!/usr/bin/env python3
"""Independent exact null-frame B(s) and W2/W3 sign controls."""

from __future__ import annotations

import hashlib
import itertools
import json
import math
import struct
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
FRAME = ROOT / "results/direct_splitting_grade14_frame_join_20261031/receipt.json"
OUT = ROOT / "results/direct_splitting_grade14_weyl_controls_20261031/receipt.json"
GAMMA_SHA = "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b"
FRAME_SHA = "c7ed51f46e0abed88ce536a21259881e36e5bd31fa2a9b8526e85c351ea62d26"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def c(a: int) -> int:
    return -1 if (a & 5).bit_count() & 1 else 1


def bilinear(i: int, j: int) -> tuple[int, int]:
    """Return (coefficient, power of s) for B_ij(s)."""
    if i >= 16 and j >= 16 and i + j == 47:
        return -c(min(i, j) - 16), 0
    if i < 16 and j < 16 and i + j == 15:
        return c(min(i, j)), 1
    return 0, 0


def add(out: dict[tuple[tuple[int, ...], int], Fraction],
        inp: dict[tuple[tuple[int, ...], int], Fraction], factor: Fraction = Fraction(1),
        power: int = 0) -> None:
    for (mask, degree), value in inp.items():
        key = mask, degree + power
        out[key] = out.get(key, Fraction(0)) + factor * value
        if not out[key]:
            del out[key]


def normal_word(word: tuple[int, ...]) -> dict[tuple[tuple[int, ...], int], Fraction]:
    for i in range(len(word) - 1):
        left, right = word[i], word[i + 1]
        if left == right:
            coefficient, power = bilinear(left, right)
            return {((word[:i] + word[i + 2 :]), power): Fraction(coefficient)} if coefficient else {}
        if left > right:
            swapped = word[:i] + (right, left) + word[i + 2 :]
            result: dict[tuple[tuple[int, ...], int], Fraction] = {}
            add(result, normal_word(swapped), Fraction(-1))
            coefficient, power = bilinear(left, right)
            if coefficient:
                add(result, normal_word(word[:i] + word[i + 2 :]), Fraction(2 * coefficient), power)
            return result
    return {(word, 0): Fraction(1)}


def weyl(indices: tuple[int, ...]) -> dict[tuple[tuple[int, ...], int], Fraction]:
    result: dict[tuple[tuple[int, ...], int], Fraction] = {}
    for permutation in itertools.permutations(indices):
        inversions = sum(permutation[i] > permutation[j]
                         for i in range(len(indices)) for j in range(i + 1, len(indices)))
        factor = Fraction(-1 if inversions & 1 else 1, math.factorial(len(indices)))
        add(result, normal_word(permutation), factor)
    return result


def encode(value: dict[tuple[tuple[int, ...], int], Fraction]) -> list[dict]:
    return [{"ordered_D": list(mask), "s_power": power, "numerator": coefficient.numerator,
             "denominator": coefficient.denominator}
            for (mask, power), coefficient in sorted(value.items())]


def main() -> None:
    if sha(GAMMA) != GAMMA_SHA or sha(FRAME) != FRAME_SHA:
        raise AssertionError("bound gamma/frame drift")
    if json.loads(FRAME.read_text())["physical_uniformizer"] != "s=p(t)^2=-t":
        raise AssertionError("physical uniformizer drift")
    blob = GAMMA.read_bytes()
    if blob[:8] != b"SQPGATE1":
        raise AssertionError("gamma magic")
    gamma = struct.unpack_from("<11264h", blob, 72)
    checks = 0
    for vector in (1, 6):
        for i in range(32):
            for j in range(32):
                charge = -1 if (i & 21).bit_count() & 1 else 1
                actual = charge * gamma[1024 * vector + (31 - i) * 32 + j]
                coefficient, power = bilinear(i, j)
                expected = coefficient if (vector == 1 and power == 0) or (
                    vector == 6 and power == 1) else 0
                if actual != expected:
                    raise AssertionError("B(v1)/B(w1) gamma mismatch")
                checks += 1
    expected = {
        "radical_W2": {((0, 15), 0): Fraction(1), ((), 1): Fraction(-1)},
        "active_W2": {((16, 31), 0): Fraction(1), ((), 0): Fraction(1)},
        "radical_active_W3": {((0, 15, 16), 0): Fraction(1), ((16,), 1): Fraction(-1)},
        "active_radical_W3": {((0, 16, 31), 0): Fraction(1), ((0,), 0): Fraction(1)},
    }
    inputs = {
        "radical_W2": (0, 15),
        "active_W2": (16, 31),
        "radical_active_W3": (0, 15, 16),
        "active_radical_W3": (0, 16, 31),
    }
    canaries = {}
    for name, indices in inputs.items():
        actual = weyl(indices)
        if actual != expected[name]:
            raise AssertionError(f"Weyl sign canary {name}")
        canaries[name] = encode(actual)
    wrong_radical_sign = dict(expected["radical_W2"])
    wrong_radical_sign[((), 1)] = Fraction(1)
    if wrong_radical_sign == weyl(inputs["radical_W2"]):
        raise AssertionError("radical sign mutation not detected")
    report = {
        "schema": "direct-splitting-grade14-weyl-controls-v1",
        "passed": True,
        "gamma_sha256": GAMMA_SHA,
        "frame_receipt_sha256": FRAME_SHA,
        "bilinear_gamma_entry_checks": checks,
        "bilinear": "B(t_a,t_b)=-c_a delta_(a+b,15); B(r_a,r_b)=s c_a delta_(a+b,15); B(r_a,t_b)=0",
        "canaries": canaries,
        "radical_pair_sign_mutation_detected": True,
        "s_degree_upper_bound": 7,
        "bound_reason": "Exterior coefficient order k<=3 plus at most floor(r/2)<=4 radical pair contractions; each radical contraction contributes one s and reduces radical PBW degree by two.",
        "boundary": "Exact gamma and W2/W3 controls only; no full W8 reduction, source constraints, Fhat or intrinsic low-type result.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "gamma_checks": checks, "receipt": str(OUT.relative_to(ROOT))}))


if __name__ == "__main__":
    main()
