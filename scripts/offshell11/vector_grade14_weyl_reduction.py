#!/usr/bin/env python3
"""Exact Weyl-to-PBW reduction of physical degree-14 vector symbols."""

from __future__ import annotations

import hashlib
import json
import struct
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "results/direct_splitting_grade14_physical_series_20261031"
SOURCE_RECEIPT_SHA = "65d4c364f78a6179524fca3d3009f181a0bef88aab8ff0fdefde9ad7da3a8878"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
GAMMA_SHA = "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b"
OUT = ROOT / "results/direct_splitting_grade14_weyl_20261031"
DENOMINATOR = 130
MAGIC = b"V14WYL01"


def sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def metric_sign(a: int) -> int:
    return -1 if (a & 5).bit_count() % 2 else 1


def pairing(i: int, j: int) -> tuple[int, int]:
    """Return (integer coefficient, s degree) of B(D_i,D_j)."""
    if i < 16 and j < 16 and i + j == 15:
        return metric_sign(i), 1
    if i >= 16 and j >= 16 and i + j == 47:
        return -metric_sign(i - 16), 0
    return 0, 0


@lru_cache(maxsize=65536)
def weyl(mask: int) -> tuple[tuple[int, int, int], ...]:
    """Chevalley antisymmetrization in increasing D-label order."""
    if not mask:
        return ((0, 0, 1),)
    bit = mask & -mask
    i = bit.bit_length() - 1
    rest = mask ^ bit
    out: dict[tuple[int, int], int] = defaultdict(int)
    for word, degree, coefficient in weyl(rest):
        out[word | bit, degree] += coefficient
    partner = (15 - i) if i < 16 else (47 - i)
    if rest & (1 << partner):
        b, bdegree = pairing(i, partner)
        if not b:
            raise AssertionError("missing complementary pairing")
        position = (rest & ((1 << partner) - 1)).bit_count()
        contraction = -b if position % 2 == 0 else b
        for word, degree, coefficient in weyl(rest ^ (1 << partner)):
            out[word, degree + bdegree] += contraction * coefficient
    return tuple((word, degree, value) for (word, degree), value in sorted(out.items()) if value)


def check_gamma() -> None:
    blob = GAMMA.read_bytes()
    if sha(blob) != GAMMA_SHA or blob[:8] != b"SQPGATE1":
        raise AssertionError("canonical gamma input drift")
    gamma = struct.unpack_from("<11264h", blob, 8 + 64)
    checks = 0
    for vector in (1, 6):
        for row in range(32):
            charge = -1 if (row & 21).bit_count() % 2 else 1
            for col in range(32):
                actual = charge * gamma[vector * 1024 + (31 - row) * 32 + col]
                expected = 0
                if vector == 1 and row >= 16 and col >= 16 and row + col == 47:
                    expected = -metric_sign(row - 16)
                if vector == 6 and row < 16 and col < 16 and row + col == 15:
                    expected = metric_sign(row)
                if actual != expected:
                    raise AssertionError(f"physical null gamma pairing mismatch {vector},{row},{col}")
                checks += 1
    if checks != 2048:
        raise AssertionError("gamma coverage drift")


def main() -> None:
    check_gamma()
    if weyl((1 << 16) | (1 << 31)) != ((0, 0, 1), ((1 << 16) | (1 << 31), 0, 1)):
        raise AssertionError("active W2 sign canary")
    if weyl((1 << 0) | (1 << 15)) != ((0, 1, -1), ((1 << 0) | (1 << 15), 0, 1)):
        raise AssertionError("radical W2 sign canary")
    if weyl((1 << 0) | (1 << 15) | (1 << 16)) != (
        (1 << 16, 1, -1), ((1 << 0) | (1 << 15) | (1 << 16), 0, 1)):
        raise AssertionError("mixed W3 radical sign canary")
    if weyl((1 << 0) | (1 << 16) | (1 << 31)) != (
        (1 << 0, 0, 1), ((1 << 0) | (1 << 16) | (1 << 31), 0, 1)):
        raise AssertionError("mixed W3 active sign canary")
    source_blob = (SOURCE / "receipt.json").read_bytes()
    if sha(source_blob) != SOURCE_RECEIPT_SHA:
        raise AssertionError("physical series receipt drift")
    source_receipt = json.loads(source_blob)
    if not source_receipt.get("passed") or source_receipt.get("columns") != 44:
        raise AssertionError("physical series not sealed")
    layers: list[list[dict[int, Fraction]]] = []
    for order in range(4):
        blob = (SOURCE / f"payload-s{order}.json").read_bytes()
        if sha(blob) != source_receipt["output_payload_sha256_by_order"][str(order)]:
            raise AssertionError("physical series layer drift")
        payload = json.loads(blob)
        if payload.get("order_in_s") != order or len(payload["columns"]) != 11:
            raise AssertionError("physical series shape")
        layer: list[dict[int, Fraction]] = []
        for vector, column in enumerate(payload["columns"]):
            if column["physical_vector_index"] != vector:
                raise AssertionError("physical column order drift")
            entries = {mask: Fraction(num, den) for mask, num, den in column["target"]}
            if len(entries) != column["target_terms"] or any(m.bit_count() != 8 for m in entries):
                raise AssertionError("noncanonical exterior-eight source")
            layer.append(entries)
        layers.append(layer)
    OUT.mkdir(parents=True, exist_ok=True)
    output_hashes: dict[str, str] = {}
    counts: list[dict[str, object]] = []
    maximum = 0
    for vector in range(11):
        coefficients: dict[tuple[int, int], int] = defaultdict(int)
        top_symbols: dict[tuple[int, int], int] = {}
        for order in range(4):
            for mask, value in layers[order][vector].items():
                integer = value * DENOMINATOR
                if integer.denominator != 1:
                    raise AssertionError("global integer denominator too small")
                scaled = int(integer)
                top_symbols[order, mask] = scaled
                for word, extra_degree, sign in weyl(mask):
                    coefficients[order + extra_degree, word] += scaled * sign
        coefficients = {key: value for key, value in coefficients.items() if value}
        if any(coefficients.get(key) != value for key, value in top_symbols.items()):
            raise AssertionError("exterior-eight principal symbol reconstruction")
        if any(degree > 7 or word.bit_count() > 8 or not -(1 << 63) <= value < (1 << 63)
               for (degree, word), value in coefficients.items()):
            raise AssertionError("degree, PBW width, or signed64 bound")
        by_degree: dict[str, int] = {}
        for degree, _ in coefficients:
            by_degree[str(degree)] = by_degree.get(str(degree), 0) + 1
        maximum = max(maximum, *(abs(value) for value in coefficients.values()))
        records = sorted((degree, word, value) for (degree, word), value in coefficients.items())
        data = bytearray(MAGIC)
        data.extend(struct.pack("<IIIII", 1, vector, len(records), DENOMINATOR, 7))
        for degree, word, value in records:
            data.extend(struct.pack("<BIq", degree, word, value))
        path = OUT / f"physical-vector-{vector:02d}.bin"
        path.write_bytes(data)
        output_hashes[str(vector)] = sha(data)
        counts.append({"vector": vector, "records": len(records), "by_s_degree": by_degree})
    receipt = {
        "schema": "direct-splitting-grade14-weyl-pbw-series-v1",
        "passed": True,
        "physical_series_receipt_sha256": SOURCE_RECEIPT_SHA,
        "gamma_sha256": GAMMA_SHA,
        "null_gamma_pairing_checks": 2048,
        "denominator": DENOMINATOR,
        "maximum_integer_coefficient": maximum,
        "operator_series_through_s_degree": 7,
        "principal_symbol_reconstructed_for_all_44_input_columns": True,
        "binary_payload_sha256_by_physical_vector": output_hashes,
        "counts": counts,
        "boundary": "Exact Weyl-to-PBW operator series only. No M_sigma, N_old, Fhat composition, source preimage, or intrinsic low-type comparison.",
    }
    (OUT / "receipt.json").write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "total_records": sum(x["records"] for x in counts),
                      "maximum_integer_coefficient": maximum, "receipt": str((OUT / "receipt.json").relative_to(ROOT))}, sort_keys=True))


if __name__ == "__main__":
    main()
