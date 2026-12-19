#!/usr/bin/env python3
"""Exact first null-fiber gate for the polarized normalized 935 operator.

This computes only the semisimple Cl16 quotient of the 11 polarization
operators.  It does not compute the constrained image or its intrinsic fiber.
"""

from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "results/momentum_quartic_935_target_transport_v2/normal.json.bin"
JOIN = ROOT / "results/momentum_quartic_935_source_target_join_v1/sealed_report.json"
FOCK = ROOT / "cuda/scalar_120_null_symbol_v3.cu"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OUT = ROOT / "results/direct_splitting_grade14_null_semisimple_20261031/receipt.json"
PRIMES = (65_521, 1_000_000_007, 1_000_000_009)
SOURCE_SHA256 = "b92510d471176cce0f20c4d2e81a84fce77d05a0332ebe2cf60931ec847e9840"
JOIN_SHA256 = "ffb24d48cd7df8d0799a676bc65d116395b1095c71f8407337b867382b054e27"
FOCK_SHA256 = "e01bdb3cc7345f8abce12047b63fe8c4fbb60a104373dca195f60ee66110d96d"
GAMMA_SHA256 = "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b"


def digest(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def active_word(mask: int, state: int) -> tuple[int, int]:
    """Literal port of null120::direct, including its Weyl pair contraction."""
    seq = [g for a in range(8) for g in (a, 15 - a) if mask & (1 << g)]
    inversions = sum(seq[i] > seq[j] for i in range(len(seq)) for j in range(i + 1, len(seq)))
    coefficient = -1 if inversions & 1 else 1
    target = state
    for a in range(7, -1, -1):
        annihilator = bool(mask & (1 << a))
        creator = bool(mask & (1 << (15 - a)))
        metric = 1 if (a & 5).bit_count() & 1 else -1
        if annihilator and creator:
            coefficient *= metric * (-1 if target & (1 << a) else 1)
        elif annihilator or creator:
            if bool(target & (1 << a)) != annihilator:
                return 0, target
            coefficient *= -1 if (target & ((1 << a) - 1)).bit_count() & 1 else 1
            if annihilator:
                coefficient *= 2 * metric
            target ^= 1 << a
    return coefficient, target


def matrix(terms: list[tuple[int, int]]) -> list[list[int]]:
    result = [[0] * 256 for _ in range(256)]
    for mask, value in terms:
        if mask & 0xFFFF or mask.bit_count() != 8:
            raise AssertionError("highest seed must use eight active upper-half D labels")
        for column in range(256):
            coefficient, row = active_word(mask >> 16, column)
            result[row][column] += value * coefficient
    return result


def determinant_mod(a: list[list[int]], prime: int) -> tuple[int, int]:
    matrix_mod = [[value % prime for value in row] for row in a]
    n = len(a)
    determinant = 1
    rank = 0
    for col in range(n):
        pivot = next((r for r in range(rank, n) if matrix_mod[r][col]), None)
        if pivot is None:
            continue
        if pivot != rank:
            matrix_mod[pivot], matrix_mod[rank] = matrix_mod[rank], matrix_mod[pivot]
            determinant = -determinant
        value = matrix_mod[rank][col]
        determinant = determinant * value % prime
        inverse = pow(value, -1, prime)
        for r in range(rank + 1, n):
            factor = matrix_mod[r][col] * inverse % prime
            if factor:
                for c in range(col + 1, n):
                    matrix_mod[r][c] = (matrix_mod[r][c] - factor * matrix_mod[rank][c]) % prime
                matrix_mod[r][col] = 0
        rank += 1
    return rank, determinant if rank == n else 0


def main() -> None:
    blob = SOURCE.read_bytes()
    if digest(blob) != SOURCE_SHA256 or digest(JOIN.read_bytes()) != JOIN_SHA256:
        raise AssertionError("sealed 935 input drift")
    if digest(FOCK.read_bytes()) != FOCK_SHA256:
        raise AssertionError("Fock convention drift")
    gamma_blob = GAMMA.read_bytes()
    if digest(gamma_blob) != GAMMA_SHA256 or gamma_blob[:8] != b"SQPGATE1":
        raise AssertionError("canonical gamma drift")
    gamma = struct.unpack_from("<11264h", gamma_blob, 8 + 64)
    for row in range(32):
        for column in range(32):
            charge = -1 if (row & 21).bit_count() & 1 else 1
            bilinear = charge * gamma[1024 + (31 - row) * 32 + column]
            a = min(row, column) - 16
            want = (1 if (a & 5).bit_count() & 1 else -1) if (
                row >= 16 and column >= 16 and row + column == 47
            ) else 0
            if bilinear != want:
                raise AssertionError("null gamma/Fock half mismatch")
    if blob[:8] != b"D935TR01":
        raise AssertionError("transport magic drift")
    header = struct.unpack_from("<8I", blob, 8)
    if header != (1, 8, 222, 198, 935, 4675, 40, 0):
        raise AssertionError("transport header drift")
    offset = 8 + 32 + 704 + 935 * 4
    count = header[3]
    masks = struct.unpack_from(f"<{count}I", blob, offset)
    values = struct.unpack_from(f"<{count}q", blob, offset + count * 4)
    if len(blob) != offset + count * 12:
        raise AssertionError("transport size drift")
    terms = list(zip(masks, values))
    if len(set(masks)) != count or max(abs(v) for v in values) != 7:
        raise AssertionError("transport seed drift")
    join = json.loads(JOIN.read_text())
    if not join.get("passed") or "equal to 6 I" not in join.get("boundary", ""):
        raise AssertionError("normalized join drift")

    highest = matrix(terms)
    # The normalized map is 6 times this primitive highest seed.  A common
    # nonzero scalar does not alter the ranks below.
    even = [u for u in range(256) if u.bit_count() % 2 == 0]
    odd = [u for u in range(256) if u.bit_count() % 2 == 1]
    if len(even) != 128 or len(odd) != 128:
        raise AssertionError("Fock parity split")
    if any(highest[r][c] for r in odd for c in range(256)) or any(
        highest[r][c] for r in range(256) for c in odd
    ):
        raise AssertionError("odd block unexpectedly active")
    even_block = [[highest[r][c] for c in even] for r in even]
    modular = {str(p): dict(zip(("rank", "determinant"), determinant_mod(even_block, p))) for p in PRIMES}
    if any(item["rank"] != 128 or not item["determinant"] for item in modular.values()):
        raise AssertionError("even block not invertible")

    # At p=+e1 the active D labels are the upper 16.  The 935 target seed
    # contains eight upper labels.  Each transverse polarization has first
    # weight 3e1, forcing seven upper and one lower label; the opposite-null
    # polarization has first weight 2e1, forcing six upper and two lower.
    # Hence their semisimple Cl16 projections are exactly zero, independent
    # of unexported descendant coefficients.
    polarizations = [
        {"source_vector": v, "upper_d_labels": 8 if v == 0 else (6 if v == 1 else 7),
         "semisimple_projection": "highest_198_terms" if v == 0 else "zero_by_weight"}
        for v in range(11)
    ]
    wrong_sign = matrix([(masks[0], -values[0]), *terms[1:]])
    removed = matrix(terms[1:])
    # Omitting the bound Lambda8(C) transport bit-reverses every highest
    # mask into the radical half.  Its actual semisimple matrix is zero.
    untransported_masks = [int(f"{m:032b}"[::-1], 2) for m in masks]
    untransported_active_terms = [
        (m, v) for m, v in zip(untransported_masks, values) if (m & 0xFFFF) == 0
    ]
    untransported_matrix = matrix(untransported_active_terms)
    if any(v for row in untransported_matrix for v in row):
        raise AssertionError("untransported seed unexpectedly survives quotient")
    altered_parity = [row[:] for row in highest]
    altered_parity[odd[0]][odd[0]] += 1
    parity_rejected = any(altered_parity[r][c] for r in odd for c in range(256))
    controls = {
        "sign_flip_changes_exact_matrix": wrong_sign != highest,
        "term_removal_changes_exact_matrix": removed != highest,
        "missing_D_transport_changes_exact_matrix": untransported_matrix != highest,
        "odd_block_mutation_rejected": parity_rejected,
    }
    if not all(controls.values()):
        raise AssertionError("mutation control failed")
    raw = b"".join(struct.pack("<q", value) for row in highest for value in row)
    report = {
        "schema": "direct-splitting-grade14-null-semisimple-gate-v1",
        "passed": True,
        "source_sha256": digest(blob),
        "normalized_join_sha256": digest(JOIN.read_bytes()),
        "fock_circuit_sha256": digest(FOCK.read_bytes()),
        "canonical_gamma_sha256": digest(gamma_blob),
        "null_gamma_bilinear_checks": 1024,
        "source_seed_terms": count,
        "source_seed_max_abs": max(abs(v) for v in values),
        "normalized_highest_factor": 6,
        "ray": "highest Chevalley null p=+e1; active D labels 16..31",
        "polarizations": polarizations,
        "active_fock_dimension": 256,
        "active_even_rows_columns": 128,
        "odd_rows_columns_exactly_zero": True,
        "highest_matrix_nonzero_entries": sum(bool(x) for row in highest for x in row),
        "highest_matrix_sha256": digest(raw),
        "untransported_matrix_sha256": digest(b"".join(
            struct.pack("<q", value) for row in untransported_matrix for value in row
        )),
        "even_block_determinants_mod_primes": modular,
        "horizontal_semisimple_rank": 128,
        "controls": controls,
        "boundary": "Only the null semisimple Cl16 projection of L14 is tested. Rank defect proves L14 is not surjective on U at the null fiber; it does not determine the intrinsic constrained F-image or its physical low types.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "rank": 128, "receipt": str(OUT.relative_to(ROOT))}))


if __name__ == "__main__":
    main()
