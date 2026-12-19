#!/usr/bin/env python3
"""Independent full-row audit of the seven-column gauge-highest streams."""

import hashlib
import json
import struct
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
STREAM = ROOT / "docs/11d-offshell-work/P06/psi-gauge-active-q2-stream-v1"
OUT = ROOT / "docs/11d-offshell-work/P06/actual-image-psi-q2-seven-column-independent-audit.json"
PRIME = 2147483647
NAMES = ("q0-1", "q0-2", "q0-3", "q1-symmetric", "spinor", "q2-30001-1", "q2-30001-2")


def load(prefix, name):
    path = STREAM / f"{prefix}{name}.bin"
    blob = path.read_bytes()
    assert blob[:8] == b"P06GAV1\0"
    cells, grade = struct.unpack_from("<II", blob, 8)
    assert cells == 2400846 and grade in (17, 19, 21)
    offset = 16
    channels = []
    for _ in range(4):
        count = struct.unpack_from("<I", blob, offset)[0]
        offset += 4
        entries = {}
        last = -1
        for _ in range(count):
            cell, value = struct.unpack_from("<Iq", blob, offset)
            offset += 12
            assert last < cell < cells and value
            entries[cell] = value
            last = cell
        channels.append(entries)
    assert offset == len(blob)
    return channels, hashlib.sha256(blob).hexdigest()


def determinant(matrix):
    a = [[Fraction(v) for v in row] for row in matrix]
    result = Fraction(1)
    for i in range(len(a)):
        j = next((j for j in range(i, len(a)) if a[j][i]), None)
        assert j is not None
        if j != i:
            a[i], a[j] = a[j], a[i]
            result = -result
        pivot = a[i][i]
        result *= pivot
        for j in range(i + 1, len(a)):
            factor = a[j][i] / pivot
            for k in range(i, len(a)):
                a[j][k] -= factor * a[i][k]
    assert result.denominator == 1
    return int(result)


def audit_branch(columns, indices, recorded):
    rows = {}
    for column, channels in enumerate(columns):
        for channel in indices:
            for cell, value in channels[channel].items():
                row = rows.setdefault((channel, cell), [0] * len(NAMES))
                row[column] = value

    basis = []
    pivots = []
    for key, row in sorted(rows.items()):
        residue = [value % PRIME for value in row]
        for index, normalized in basis:
            coefficient = residue[index]
            if coefficient:
                residue = [(a - coefficient * b) % PRIME
                           for a, b in zip(residue, normalized)]
        index = next((i for i, value in enumerate(residue) if value), None)
        if index is not None:
            inverse = pow(residue[index], -1, PRIME)
            basis.append((index, [(inverse * value) % PRIME for value in residue]))
            pivots.append((key, row))

    kernel = recorded["integer_kernel_basis"]
    assert len(kernel) == 2 and all(len(vector) == len(NAMES) for vector in kernel)
    for row in rows.values():
        for vector in kernel:
            assert sum(a * b for a, b in zip(row, vector)) == 0
    assert len(basis) == 5 and len(rows) == 58730
    assert [list(key) for key, _ in pivots] == [
        [entry["channel"], entry["cell"]] for entry in recorded["pivot_rows"]
    ]
    minor = determinant([row[:5] for _, row in pivots])
    assert minor == recorded["first_five_pivot_minor"] and minor
    return {
        "occupied_rows": len(rows),
        "rank_mod_2147483647": len(basis),
        "exact_rank": len(NAMES) - len(kernel),
        "exact_nullity": len(kernel),
        "pivot_channel_cells": [list(key) for key, _ in pivots],
        "first_five_pivot_minor": minor,
        "all_rows_annihilate_two_recorded_kernels": True,
    }


def main():
    result = {}
    kernels = {}
    for chirality, prefix, expected in (
        ("plus", "", "55ff9c24c57591ba66a89d451c029c66c8f57454b3192fee2c7a346457ec8359"),
        ("minus", "opposite-", "3ac26888a7f587b5a784916a918554fc44f0bf7d68b334968ad5d589d271765d"),
    ):
        receipt_path = STREAM / f"{prefix}seven-column-rank.json"
        receipt_blob = receipt_path.read_bytes()
        assert hashlib.sha256(receipt_blob).hexdigest() == expected
        recorded = json.loads(receipt_blob)
        assert tuple(recorded["columns"]) == NAMES
        columns = []
        hashes = {}
        for name in NAMES:
            channel, digest = load(prefix, name)
            assert digest == recorded["stream_sha256"][f"{prefix}{name}.bin"]
            columns.append(channel)
            hashes[f"{prefix}{name}.bin"] = digest
        branches = {}
        for branch, indices in (("C_plus", (0, 1, 3)), ("C_minus", (0, 2, 3))):
            branches[branch] = audit_branch(columns, indices, recorded["branch_ranks"][branch])
            kernels[(chirality, branch)] = recorded["branch_ranks"][branch]["integer_kernel_basis"]
        result[chirality] = {"receipt_sha256": expected, "stream_sha256": hashes, "branches": branches}
    for branch in ("C_plus", "C_minus"):
        assert kernels[("plus", branch)] == kernels[("minus", branch)]
    payload = {
        "schema": "p06-psi-seven-column-independent-full-row-audit-v1",
        "passed": True,
        "columns": NAMES,
        "streams": result,
        "same_integer_kernel_both_chiralities": True,
        "proof": "Each nonzero five-row minor gives rank at least five over characteristic zero; two independent integer kernel vectors annihilate every occupied row exactly, giving rank at most five.",
        "scope": "Pure-gauge highest vectors at p=z only. Transverse source membership and image rank are not tested.",
    }
    OUT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    print(hashlib.sha256(OUT.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
