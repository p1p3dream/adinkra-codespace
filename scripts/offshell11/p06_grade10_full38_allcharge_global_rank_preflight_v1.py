#!/usr/bin/env python3
"""Find a compact full-charge Fhat witness on all 38 grade-ten sources."""

import hashlib
import json
import mmap
import random
import struct
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
RUN = BASE / "curvature-fourform-grade10-full38-allcharge-v2"
GPU = BASE / "actual-image-curvature-fourform-grade10-full38-allcharge-gpu-run-v2.json"
SOURCE = BASE / "actual-image-curvature-fourform-grade10-full38-stream-rank.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-full38-allcharge-global-rank-preflight-v1.json"
PRIMES = (1000003, 1000033, 2147483647)


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def add_pivot(row, pivots, prime):
    work = [value % prime for value in row]
    for column, pivot in pivots.items():
        if work[column]:
            factor = work[column]
            work = [(a - factor * b) % prime for a, b in zip(work, pivot)]
    column = next((i for i, value in enumerate(work) if value), None)
    if column is None:
        return False
    inverse = pow(work[column], -1, prime)
    pivots[column] = [(value * inverse) % prime for value in work]
    return True


def lookup(blob, key):
    assert blob[:8] == b"P06GAV1\0"
    assert struct.unpack_from("<I", blob, 8)[0] == 1639960
    count, = struct.unpack_from("<I", blob, 16)
    lo, hi = 0, count
    offset = 20
    while lo < hi:
        middle = (lo + hi) // 2
        cell, = struct.unpack_from("<I", blob, offset + 12 * middle)
        if cell < key:
            lo = middle + 1
        else:
            hi = middle
    if lo < count:
        cell, value = struct.unpack_from("<Iq", blob, offset + 12 * lo)
        if cell == key:
            return value
    return 0


def main():
    assert not OUT.exists()
    gpu = json.loads(GPU.read_text())
    source = json.loads(SOURCE.read_text())
    assert gpu["passed"] and source["passed"]
    assert len(gpu["columns"]) == 38
    streams = []
    hashes = {}
    try:
        for index, entry in enumerate(gpu["columns"]):
            path = RUN / f"column{index:02d}-normal.bin"
            digest = sha(path)
            assert digest == entry["normal_bin_sha256"]
            stream = path.open("rb")
            blob = mmap.mmap(stream.fileno(), 0, access=mmap.ACCESS_READ)
            assert struct.unpack_from("<I", blob, 12)[0] == entry["formal_degree"]
            streams.append((stream, blob))
            hashes[path.name] = digest
        rng = random.Random(20261101)
        candidates = [0, 2, 3, 6, 7, 22, 38, 90, 866998, 866999]
        candidates.extend(rng.randrange(1639960) for _ in range(10000))
        selected = []
        pivots = {}
        for key in candidates:
            row = [lookup(blob, key) for _, blob in streams]
            if add_pivot(row, pivots, PRIMES[0]):
                selected.append([key, *row])
                print("rank", len(selected), "cell", key, flush=True)
                if len(selected) == 38:
                    break
        assert len(selected) == 38
        ranks = {}
        for prime in PRIMES:
            basis = {}
            for row in selected:
                add_pivot(row[1:], basis, prime)
            ranks[str(prime)] = len(basis)
        assert all(value == 38 for value in ranks.values())
        receipt = {
            "schema": "p06-grade10-full38-allcharge-global-rank-preflight-v1",
            "passed": True,
            "scope": "The full intrinsic unfiltered Fhat map is injective on the complete 38-dimensional homogeneous grade-ten source space at normalized nonnull p=z, in exact characteristic zero by a 38-row modular witness at three primes. This is source/image-only and makes no null-selector or parent claim.",
            "full38_image_witness_rows": selected,
            "modular_ranks": ranks,
            "normal_binary_sha256": hashes,
            "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (GPU, SOURCE)},
        }
        OUT.write_text(json.dumps(receipt, sort_keys=True, separators=(",", ":")) + "\n")
        print(OUT, sha(OUT))
    finally:
        for stream, blob in streams:
            blob.close()
            stream.close()


if __name__ == "__main__":
    main()
