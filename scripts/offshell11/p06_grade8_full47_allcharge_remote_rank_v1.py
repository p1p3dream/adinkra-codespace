#!/usr/bin/env python3
"""Exact C upper bounds and modular full-charge Fhat lower bounds on all47 sources."""
from __future__ import annotations

from fractions import Fraction
from hashlib import sha256
import itertools
import json
import mmap
from pathlib import Path
import struct


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
RUN = P06 / "curvature-fourform-grade8-full47-allcharge-v1"
HASHES = P06 / "actual-image-curvature-fourform-grade8-full47-allcharge-gpu-remote-hashes-v1.json"
MANIFEST = P06 / "actual-image-curvature-fourform-grade8-full47-allcharge-gpu-manifest-v1.json"
OUT = P06 / "actual-image-curvature-fourform-grade8-full47-allcharge-remote-rank-v1.json"
PRIMES = (1000003, 1000033)
WIDTH = 47


def sha(path: Path) -> str:
    with path.open("rb") as stream:
        return sha256(stream.read()).hexdigest()


def parse(path: Path, degree: int) -> list[dict[int, int]]:
    with path.open("rb") as stream:
        data = mmap.mmap(stream.fileno(), 0, access=mmap.ACCESS_READ)
        assert data[:8] == b"P06GAV1\0"
        cells, found_degree = struct.unpack_from("<II", data, 8)
        assert cells == 1639960 and found_degree == degree
        offset = 16
        channels = []
        for _ in range(4):
            count, = struct.unpack_from("<I", data, offset)
            offset += 4
            records = {}
            previous = -1
            for cell, value in struct.iter_unpack("<Iq", data[offset:offset + count * 12]):
                assert previous < cell < cells and value
                records[cell] = value
                previous = cell
            offset += count * 12
            channels.append(records)
        assert offset == len(data)
        data.close()
    return channels


def modular_add(row: list[int], basis: dict[int, list[int]], prime: int) -> bool:
    vector = [x % prime for x in row]
    for pivot in sorted(basis):
        if vector[pivot]:
            factor = vector[pivot]
            prior = basis[pivot]
            vector = [(x - factor * y) % prime for x, y in zip(vector, prior)]
    pivot = next((i for i, value in enumerate(vector) if value), None)
    if pivot is None:
        return False
    factor = pow(vector[pivot], -1, prime)
    basis[pivot] = [(value * factor) % prime for value in vector]
    return True


def exact_basis(rows: list[list[int]]) -> dict[int, list[Fraction]]:
    basis = {}
    for raw in rows:
        vector = [Fraction(x) for x in raw]
        for pivot in sorted(basis):
            if vector[pivot]:
                factor = vector[pivot]
                vector = [x - factor * y for x, y in zip(vector, basis[pivot])]
        pivot = next((i for i, value in enumerate(vector) if value), None)
        if pivot is not None:
            factor = vector[pivot]
            basis[pivot] = [value / factor for value in vector]
    return basis


def check_exact_span(row: list[int], basis: dict[int, list[Fraction]]) -> None:
    vector = [Fraction(x) for x in row]
    for pivot in sorted(basis):
        if vector[pivot]:
            factor = vector[pivot]
            vector = [x - factor * y for x, y in zip(vector, basis[pivot])]
    assert not any(vector)


def main() -> None:
    assert not OUT.exists()
    hashes, manifest = (json.loads(path.read_text()) for path in (HASHES, MANIFEST))
    assert hashes["passed"] and manifest["passed"] and len(hashes["entries"]) == WIDTH
    columns = []
    for item, source in zip(hashes["entries"], manifest["ordered_columns"]):
        assert item["index"] == source["index"] and item["degree"] == source["formal_degree"]
        path = RUN / f"column{item['index']:02d}-normal.bin"
        assert sha(path) == item["normal_binary_sha256"]
        columns.append(parse(path, item["degree"]))
        print("parsed", item["index"], [len(x) for x in columns[-1]], flush=True)
    branches = {}
    for sign, constraint in (("plus", 1), ("minus", 2)):
        keys = sorted(set().union(*(set(column[constraint]) | set(column[3]) for column in columns)))
        witnesses = []
        basis_mod = {prime: {} for prime in PRIMES}
        rows_checked = 0
        for channel in (constraint, 3):
            for cell in keys:
                row = [column[channel].get(cell, 0) for column in columns]
                if not any(row):
                    continue
                changed = [modular_add(row, basis_mod[prime], prime) for prime in PRIMES]
                assert changed[0] == changed[1], (sign, channel, cell)
                if changed[0]:
                    witnesses.append({"channel": channel, "cell": cell, "row": row})
                rows_checked += 1
        c_rank = len(witnesses)
        exact = exact_basis([item["row"] for item in witnesses])
        assert len(exact) == c_rank and all(len(basis_mod[p]) == c_rank for p in PRIMES)
        for channel in (constraint, 3):
            for cell in keys:
                row = [column[channel].get(cell, 0) for column in columns]
                if any(row):
                    check_exact_span(row, exact)
        joint_mod = {prime: {} for prime in PRIMES}
        for witness in witnesses:
            assert all(modular_add(witness["row"], joint_mod[prime], prime) for prime in PRIMES)
        image_witnesses = []
        image_keys = sorted(set().union(*(column[0] for column in columns)))
        for cell in image_keys:
            row = [column[0].get(cell, 0) for column in columns]
            changed = [modular_add(row, joint_mod[prime], prime) for prime in PRIMES]
            assert changed[0] == changed[1], (sign, cell)
            if changed[0]:
                image_witnesses.append({"channel": 0, "cell": cell, "row": row})
            if len(joint_mod[PRIMES[0]]) == WIDTH:
                break
        joint_rank = len(joint_mod[PRIMES[0]])
        assert all(len(joint_mod[p]) == joint_rank for p in PRIMES)
        if joint_rank < WIDTH:
            raise RuntimeError(f"joint rank only {joint_rank}; exhaustive exact upper audit needed")
        branches[sign] = {
            "C_exact_rank": c_rank,
            "C_kernel_dimension": WIDTH - c_rank,
            "C_nonzero_rows_checked_exactly": rows_checked,
            "C_witnesses": witnesses,
            "C_plus_full_fhat_rank_at_two_primes": joint_rank,
            "full_fhat_rank_on_C_kernel": joint_rank - c_rank,
            "image_witnesses": image_witnesses,
            "last_witness_cell": image_witnesses[-1]["cell"],
        }
        print(sign, c_rank, joint_rank, joint_rank - c_rank, flush=True)
    result = {
        "schema": "p06-grade8-full47-allcharge-remote-rank-v1",
        "passed": True,
        "columns": WIDTH,
        "primes": list(PRIMES),
        "branches": branches,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (HASHES, MANIFEST)},
        "scope": "Complete grade-eight homogeneous strict regular-G4 source at generic nonnull p=z. Exact C_sigma rank from full sparse all-row span verification, full intrinsic all-charge Fhat rank on constrained C kernel from two-prime full-width witnesses. This is source/image triage only; null selector and global parent remain open.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT), flush=True)


if __name__ == "__main__":
    main()
