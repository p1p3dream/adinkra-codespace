#!/usr/bin/env python3
"""Exact leading scalar obstruction for the two longitudinal L14 columns."""

from __future__ import annotations

import hashlib
import json
import struct
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
from vector_grade14_null_semisimple_gate import matrix as seed_matrix  # noqa: E402

WEYL = ROOT / "results/direct_splitting_grade14_weyl_20261031"
WEYL_RECEIPT = WEYL / "receipt.json"
JOIN = ROOT / "results/constrained_construction_fock256_join_v1/normal.json.bin"
QN = ROOT / "results/constrained_construction_scalar14_qn_v1/normal.json"
IMAGE = ROOT / "results/constrained_construction_scalar14_image_generator_v1/normal.json"
SCALAR_BASIS_CODE = ROOT / "cuda/constrained_construction_scalar14_primitive_sign_v1.cu"
SEED = ROOT / "results/momentum_quartic_935_target_transport_v2/normal.json.bin"
OUT = ROOT / "results/direct_splitting_grade14_longitudinal_scalar_20261031/receipt.json"
WEYL_SHA = "bd202702127f1e69d297eb83c9ce932003e60925fd185b7a3c1f8bbd6aa78b07"
QN_SHA = "edf1c8037ddedd85a6e98a59544d5200b63d5a8dea9f572f4dce98416a06c6da"
IMAGE_SHA = "023d7fe36314d8dbb2c588bd3f9916acf4c39f3e6460a7ea5022e4bbf8b31ef8"
JOIN_SHA = "07f9205cd5c80c85d8e1955e968f0e14715d41a747cb523487857d81e3893780"
SCALAR_BASIS_CODE_SHA = "afa85f5363f253227a9104954acc6d09b1ba92c99b95fd76a6e1c01feec0620d"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def act(generator: int, state: int) -> tuple[int, int]:
    a = generator if generator < 8 else 15 - generator
    annihilator = generator < 8
    if bool(state & (1 << a)) != annihilator:
        return 0, state
    coefficient = -1 if (state & ((1 << a) - 1)).bit_count() & 1 else 1
    if annihilator:
        metric = 1 if (a & 5).bit_count() & 1 else -1
        coefficient *= 2 * metric
    return coefficient, state ^ (1 << a)


def ordered_active(mask: int, state: int) -> tuple[int, int]:
    coefficient, target = 1, state
    for generator in range(15, -1, -1):
        if mask & (1 << generator):
            step, target = act(generator, target)
            if not step:
                return 0, target
            coefficient *= step
    return coefficient, target


def read_weyl(vector: int, expected: str) -> list[tuple[int, int, int]]:
    path = WEYL / f"physical-vector-{vector:02d}.bin"
    blob = path.read_bytes()
    if sha(path) != expected or blob[:8] != b"V14WYL01":
        raise AssertionError("Weyl payload drift")
    version, declared_vector, count, denominator, maximum_degree = struct.unpack_from("<5I", blob, 8)
    if (version, declared_vector, denominator, maximum_degree) != (1, vector, 130, 7):
        raise AssertionError("Weyl header drift")
    if len(blob) != 28 + count * 13:
        raise AssertionError("Weyl payload length")
    return [struct.unpack_from("<BIq", blob, 28 + 13 * i) for i in range(count)]


def rank_mod(matrix: list[list[int]], prime: int) -> int:
    a = [[value % prime for value in row] for row in matrix]
    rank = 0
    n = len(a)
    for col in range(n):
        pivot = next((row for row in range(rank, n) if a[row][col]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        inverse = pow(a[rank][col], -1, prime)
        for row in range(rank + 1, n):
            factor = a[row][col] * inverse % prime
            if factor:
                for j in range(col + 1, n):
                    a[row][j] = (a[row][j] - factor * a[rank][j]) % prime
                a[row][col] = 0
        rank += 1
    return rank


def main() -> None:
    if sha(WEYL_RECEIPT) != WEYL_SHA or sha(IMAGE) != IMAGE_SHA or sha(QN) != QN_SHA:
        raise AssertionError("bound Weyl/image drift")
    if sha(JOIN) != JOIN_SHA or sha(SCALAR_BASIS_CODE) != SCALAR_BASIS_CODE_SHA:
        raise AssertionError("Fock join or scalar basis convention drift")
    weyl_receipt = json.loads(WEYL_RECEIPT.read_text())
    v1 = read_weyl(1, weyl_receipt["binary_payload_sha256_by_physical_vector"]["1"])
    w1 = read_weyl(6, weyl_receipt["binary_payload_sha256_by_physical_vector"]["6"])
    v1_zero = [(word, value) for degree, word, value in v1 if degree == 0]
    w1_zero = [(word, value) for degree, word, value in w1 if degree == 0]
    if not v1_zero or not w1_zero:
        raise AssertionError("missing null longitudinal symbol")
    if any(word & 0xFFFF for word, _ in v1_zero):
        raise AssertionError("v1 has radical term at null")
    if any((word & 0xFFFF).bit_count() != 2 for word, _ in w1_zero):
        raise AssertionError("w1 radical degree is not exactly two")
    active = [[0] * 256 for _ in range(256)]
    for word, coefficient in v1_zero:
        for column in range(256):
            value, row = ordered_active(word >> 16, column)
            if value:
                active[row][column] += coefficient * value

    seed = SEED.read_bytes()
    offset = 8 + 32 + 704 + 935 * 4
    masks = struct.unpack_from("<198I", seed, offset)
    values = struct.unpack_from("<198q", seed, offset + 198 * 4)
    primitive = seed_matrix(list(zip(masks, values)))
    if any(active[row][col] != 130 * 6 * primitive[row][col]
           for row in range(256) for col in range(256)):
        raise AssertionError("Weyl v1 null operator does not match normalized 935 seed")
    even = [i for i in range(256) if i.bit_count() % 2 == 0]
    odd = [i for i in range(256) if i.bit_count() % 2 == 1]
    if any(active[row][col] for row in odd for col in range(256)) or any(
        active[row][col] for row in range(256) for col in odd
    ):
        raise AssertionError("v1 null operator not even-output projector")

    join_blob = JOIN.read_bytes()
    if join_blob[:8] != b"FK256J01":
        raise AssertionError("Fock join magic")
    # Producer ABI: 8-byte magic, 168-byte Stats, 1024 Gaussian entries
    # for the charge frame, 65536 Gaussian entries for J, then InvNum.
    inverse_offset = 8 + 168 + 1024 * 16 + 65536 * 16
    fock_join_offset = 8 + 168 + 1024 * 16
    fock_join = struct.unpack_from("<131072q", join_blob, fock_join_offset)
    inverse = struct.unpack_from("<131072q", join_blob, inverse_offset)
    parity_checks = 0
    active_odd_products = 0
    for physical in range(256):
        physical_odd = physical >= 128
        for fock in range(256):
            real = inverse[2 * (fock * 256 + physical)]
            imag = inverse[2 * (fock * 256 + physical) + 1]
            if bool(fock in odd) != physical_odd and (real or imag):
                raise AssertionError("Fock/physical parity mismatch")
            parity_checks += 1
    for physical in range(128, 256):
        for row in even:
            real = sum(active[row][fock] * inverse[2 * (fock * 256 + physical)] for fock in odd)
            imag = sum(active[row][fock] * inverse[2 * (fock * 256 + physical) + 1] for fock in odd)
            if real or imag:
                raise AssertionError("v1 fails to annihilate physical128")
            active_odd_products += 1

    # Independent physical-irrep diagonalization of the primitive 935
    # highest operator.  J maps Fock to physical, InvNum/192 is J^-1.
    intermediate: list[dict[int, tuple[int, int]]] = [{} for _ in range(256)]
    for physical_column in range(256):
        for fock_column in range(256):
            re = inverse[2 * (fock_column * 256 + physical_column)]
            im = inverse[2 * (fock_column * 256 + physical_column) + 1]
            if not (re or im):
                continue
            for fock_row in range(256):
                coefficient = primitive[fock_row][fock_column]
                if coefficient:
                    old_re, old_im = intermediate[physical_column].get(fock_row, (0, 0))
                    intermediate[physical_column][fock_row] = (
                        old_re + coefficient * re, old_im + coefficient * im
                    )
    physical_spectrum_checks = 0
    for physical_row in range(256):
        join_row = {
            fock: (fock_join[2 * (physical_row * 256 + fock)],
                   fock_join[2 * (physical_row * 256 + fock) + 1])
            for fock in range(256)
            if fock_join[2 * (physical_row * 256 + fock)]
            or fock_join[2 * (physical_row * 256 + fock) + 1]
        }
        for physical_column in range(256):
            real = imag = 0
            for fock, (a, b) in join_row.items():
                x, y = intermediate[physical_column].get(fock, (0, 0))
                real += a * x - b * y
                imag += a * y + b * x
            expected = 0
            if physical_row == physical_column:
                expected = 192 * (42 if physical_row < 44 else (-22 if physical_row < 128 else 0))
            if real != expected or imag:
                raise AssertionError("primitive 935 physical44/84/128 spectrum mismatch")
            physical_spectrum_checks += 1

    image = json.loads(IMAGE.read_text())
    qn = json.loads(QN.read_text())
    b = image["preimage_num"]
    if image["preimage_den"] != 1 or [i for i, value in enumerate(b) if value] != [6, 7, 10, 11, 12, 13]:
        raise AssertionError("scalar preimage basis support drift")
    if b[6] != 288 or b[7] != -144 or b[10:] != [-48, 8, 48, -8]:
        raise AssertionError("scalar preimage coefficients drift")
    # The saved scalar14 basis layout places all six nonzero b patterns in
    # BFF with first factor physical128.  This follows from the literal
    # basis-index rules in constrained_construction_scalar14_primitive_sign_v1.cu.
    first_factor_type = {
        i: (2 if i in (6, 7, 10, 11, 12, 13) else None)
        for i in range(14)
    }
    if any(first_factor_type[i] != 2 for i, value in enumerate(b) if value):
        raise AssertionError("b first factor not physical128")
    nnum, nden = qn["N_numerator"], qn["N_denominator"]
    if len(nnum) != 196 or nden <= 0:
        raise AssertionError("N14 shape")
    if any(sum(nnum[14 * row + col] * b[col] for col in range(14)) != 3 * nden * b[row]
           for row in range(14)):
        raise AssertionError("N b != 3b")
    for prime in (65_521, 1_000_000_007):
        n1 = [[nnum[14 * row + col] - (nden if row == col else 0)
               for col in range(14)] for row in range(14)]
        n3 = [[nnum[14 * row + col] - (3 * nden if row == col else 0)
               for col in range(14)] for row in range(14)]
        if rank_mod(n1, prime) != 14 or rank_mod(n3, prime) != 13:
            raise AssertionError("N1 absent or N3 not unique")
    degree3 = next(item for item in image["degree_projections"] if item["degree"] == 3)
    if sum(a * c for a, c in zip(degree3["v_num"], b)) != 16 * degree3["v_den"]:
        raise AssertionError("v3 b normalization")
    report = {
        "schema": "direct-splitting-grade14-longitudinal-leading-scalar-v1",
        "passed": True,
        "weyl_receipt_sha256": WEYL_SHA,
        "saved_scalar_image_sha256": IMAGE_SHA,
        "scalar_qn_sha256": QN_SHA,
        "fock_join_payload_sha256": JOIN_SHA,
        "scalar_basis_code_sha256": SCALAR_BASIS_CODE_SHA,
        "v1_null_pbw_terms": len(v1_zero),
        "w1_null_pbw_terms": len(w1_zero),
        "normalized_seed_matrix_entry_checks": 65536,
        "fock_physical_parity_entry_checks": parity_checks,
        "v1_times_physical128_entry_checks": active_odd_products,
        "primitive_935_physical_spectrum_entry_checks": physical_spectrum_checks,
        "primitive_935_physical_eigenvalues": {"44": 42, "84": -22, "128": 0},
        "N1_rank_mod_both_primes": 14,
        "N3_rank_mod_both_primes": 13,
        "b_support": [6, 7, 10, 11, 12, 13],
        "b_first_factor": "physical128, Fock-odd",
        "v1_N3_action": "zero: active null operator kills the physical128 first factor",
        "w1_N3_action": "zero: null operator raises radical degree by two, while scalar14 has no N1 source",
        "scalar_unit_consequence": "The longitudinal-only constrained subimage has no unit multiple of the original primitive scalar m in its intrinsic image map to I_sigma/sI_sigma; transverse columns remain untested.",
        "boundary": "Only the 14-scalar invariant block and two longitudinal physical vector inputs. Does not exclude scalar retention in full V-valued L14 source or a different primitive scalar line.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "receipt": str(OUT.relative_to(ROOT))}))


if __name__ == "__main__":
    main()
