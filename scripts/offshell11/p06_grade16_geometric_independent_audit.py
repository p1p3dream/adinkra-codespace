#!/usr/bin/env python3
"""Independent sparse-row and cyclic audit of seven grade-16 calibration columns."""

from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
RUN = BASE / "curvature-fourform-grade16-geometric-stream-v1"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parse(path: Path, degree: int) -> list[dict[int, int]]:
    b = path.read_bytes()
    assert b[:8] == b"P06GAV1\0"
    cells, d = struct.unpack_from("<II", b, 8)
    assert cells == 1639960 and d == degree
    pos, out = 16, []
    for _ in range(4):
        n = struct.unpack_from("<I", b, pos)[0]
        pos += 4
        channel = {}
        for _ in range(n):
            cell, value = struct.unpack_from("<Iq", b, pos)
            pos += 12
            assert 0 <= cell < cells and value and cell not in channel
            channel[cell] = value
        out.append(channel)
    assert pos == len(b)
    return out


def cyclic_phase(mask: int, d: int) -> int:
    sign = -1 if (d * (d - 1) // 2) % 2 else 1
    for bit in range(32):
        if mask >> bit & 1:
            i = bit if bit < 16 else 31 - bit
            sign *= -1 if (i & 0xAA).bit_count() % 2 else 1
    return sign


def reverse32(x: int) -> int:
    return int(f"{x:032b}"[::-1], 2)


def rank_mod(rows: list[list[int]], prime: int = 2147483647) -> int:
    a = [[v % prime for v in row] for row in rows]
    if not a:
        return 0
    rank = 0
    for col in range(len(a[0])):
        pivot = next((j for j in range(rank, len(a)) if a[j][col]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        inv = pow(a[rank][col], -1, prime)
        a[rank] = [(x*inv) % prime for x in a[rank]]
        for j in range(rank+1, len(a)):
            if a[j][col]:
                factor = a[j][col]
                a[j] = [(x - factor*y) % prime for x, y in zip(a[j], a[rank])]
        rank += 1
        if rank == len(a):
            break
    return rank


def main() -> None:
    manifest_path = BASE / "actual-image-curvature-fourform-grade16-regular-manifest.json"
    rank_path = BASE / "actual-image-curvature-fourform-grade16-geometric-stream-rank.json"
    manifest, rank = json.loads(manifest_path.read_text()), json.loads(rank_path.read_text())
    assert manifest["passed"] and rank["passed"] and not rank["complete_g16"]
    assert rank["manifest_sha256"] == sha(manifest_path)
    entries = manifest["available_geometric_columns"]
    assert len(entries) == 7
    columns = []
    for entry in entries:
        d = entry["formal_degree"]
        blob = (ROOT / entry["payload"]).read_bytes()
        assert sha(ROOT / entry["payload"]) == entry["payload_sha256"]
        assert blob[:8] == b"P06PSGH1"
        n = struct.unpack_from("<I", blob, 8)[0]
        assert len(blob) == 12 + 12*n and n == entry["terms"]
        records = [struct.unpack_from("<Iq", blob, 12 + 12*i) for i in range(n)]
        assert records == sorted(records)
        formal = {reverse32(mask): val * cyclic_phase(mask, d) for mask, val in records}
        assert len(formal) == n and all(mask.bit_count() == d for mask in formal)
        assert list(min(formal.items())) == entry["formal_first"]
        assert list(min(records)) == entry["theta_first"]
        assert max(map(abs, formal.values())) == entry["max_abs"]

        name = entry["name"]
        path = RUN / f"{name}.bin"
        column = parse(path, d)
        columns.append(column)
        for mode in ("replay", "memcheck", "synccheck"):
            assert sha(RUN / f"{name}-{mode}.bin") == sha(path)
            assert sha(RUN / f"{name}-{mode}.json") == sha(RUN / f"{name}.json")
        assert sha(RUN / f"{name}-mutation.bin") != sha(path)

    checks = {}
    for branch, op in (("plus", 1), ("minus", 2)):
        saved = rank["branches"][branch]
        assert saved["constraint_rank"] == 3 and saved["constraint_nullity"] == 4
        assert rank_mod([x["row"] for x in saved["constraint_witnesses"]]) == 3
        kernels = saved["integer_kernel_basis"]
        assert len(kernels) == 4 and rank_mod(kernels) == 4
        count = 0
        for channel in (op, 3):
            for cell in set().union(*(col[channel].keys() for col in columns)):
                row = [col[channel].get(cell, 0) for col in columns]
                assert all(sum(x*y for x, y in zip(row, v)) == 0 for v in kernels)
                count += 1
        assert count == saved["constraint_rows_checked"] == 60612
        image_rows = [x["row"] for x in saved["constraint_witnesses"] + saved["image_witnesses"]]
        assert rank_mod(image_rows) == 5
        assert saved["constraint_plus_image_rank"] == 5
        checks[branch] = {"constraint_rows": count, "kernel_dimension": 4, "joint_rank_lower": 5}

    out = BASE / "actual-image-curvature-fourform-grade16-geometric-independent-audit.json"
    receipt = {
        "schema": "p06-grade16-geometric-independent-audit-v1",
        "passed": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (manifest_path, rank_path)},
        "payload_count": 7,
        "branches": checks,
        "scope": "Seven geometric calibration columns only. Full grade16 has six additional regular source channels; no complete grade16 kernel, selector, or off-shell inference.",
    }
    out.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(out, sha(out))


if __name__ == "__main__":
    main()
