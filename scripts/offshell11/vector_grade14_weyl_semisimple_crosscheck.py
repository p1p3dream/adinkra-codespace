#!/usr/bin/env python3
"""Independent full W8-to-PBW matrix check on the physical highest null slice."""

from __future__ import annotations

import hashlib
import json
import struct
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/offshell11"))
from vector_grade14_null_semisimple_gate import matrix as exterior_matrix  # noqa: E402

SOURCE = ROOT / "results/direct_splitting_grade14_physical_series_20261031/payload-s0.json"
SOURCE_SHA = "9bac81f73553ec11ce10232cf559298379ad31b6e2e8e0b40c212732bc966de9"
PBW = ROOT / "results/direct_splitting_grade14_weyl_20261031/physical-vector-01.bin"
WRECEIPT = ROOT / "results/direct_splitting_grade14_weyl_20261031/receipt.json"
OUT = ROOT / "results/direct_splitting_grade14_weyl_20261031/semisimple-crosscheck.json"


def act(generator: int, state: int) -> tuple[int, int] | None:
    a = generator if generator < 8 else 15 - generator
    annihilator = generator < 8
    if bool(state & (1 << a)) != annihilator:
        return None
    coefficient = -1 if (state & ((1 << a) - 1)).bit_count() % 2 else 1
    if annihilator:
        coefficient *= 2 * (1 if (a & 5).bit_count() % 2 else -1)
    return state ^ (1 << a), coefficient


def main() -> None:
    source_blob = SOURCE.read_bytes()
    if hashlib.sha256(source_blob).hexdigest() != SOURCE_SHA:
        raise AssertionError("physical exterior seed drift")
    source = json.loads(source_blob)
    column = source["columns"][1]
    terms = []
    for mask, numerator, denominator in column["target"]:
        value = Fraction(numerator, denominator)
        if value.denominator != 1:
            raise AssertionError("highest seed not integral")
        terms.append((mask, int(value)))
    if len(terms) != 198:
        raise AssertionError("highest seed size drift")
    exterior = exterior_matrix(terms)
    receipt = json.loads(WRECEIPT.read_text())
    blob = PBW.read_bytes()
    if hashlib.sha256(blob).hexdigest() != receipt["binary_payload_sha256_by_physical_vector"]["1"]:
        raise AssertionError("PBW payload drift")
    if blob[:8] != b"V14WYL01":
        raise AssertionError("PBW format drift")
    version, vector, count, denominator, max_degree = struct.unpack_from("<IIIII", blob, 8)
    if version != 1 or vector != 1 or denominator != 130 or max_degree != 7:
        raise AssertionError("PBW header drift")
    if len(blob) != 28 + 13 * count:
        raise AssertionError("PBW record length drift")
    matrix = [[0] * 256 for _ in range(256)]
    null_records = 0
    for index in range(count):
        degree, mask, coefficient = struct.unpack_from("<BIq", blob, 28 + 13 * index)
        if degree:
            continue
        null_records += 1
        if mask & 0xFFFF:
            raise AssertionError("null highest PBW word contains radical generator")
        generators = [i for i in range(16) if mask & (1 << (16 + i))]
        for column_index in range(256):
            state, value = column_index, coefficient
            for generator in reversed(generators):
                result = act(generator, state)
                if result is None:
                    value = 0
                    break
                state, factor = result
                value *= factor
            if value:
                matrix[state][column_index] += value
    if null_records != 411:
        raise AssertionError("null PBW support drift")
    if any(matrix[row][col] != denominator * exterior[row][col]
           for row in range(256) for col in range(256)):
        raise AssertionError("full semisimple matrix mismatch")
    report = {
        "passed": True,
        "source_sha256": SOURCE_SHA,
        "pbw_sha256": hashlib.sha256(blob).hexdigest(),
        "exterior_terms": len(terms),
        "null_pbw_records": null_records,
        "matrix_entries_compared": 65536,
        "scale": denominator,
        "boundary": "Full 256x256 highest null semisimple comparison only; no constrained image or intrinsic lattice.",
    }
    OUT.write_text(json.dumps(report, sort_keys=True, indent=2) + "\n")
    print(json.dumps(report, sort_keys=True))


if __name__ == "__main__":
    main()
