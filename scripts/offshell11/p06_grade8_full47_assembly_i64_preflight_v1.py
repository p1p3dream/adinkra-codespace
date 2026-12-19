#!/usr/bin/env python3
"""Order-independent signed-64-bit bound for the grade-eight PBW assembly."""
from __future__ import annotations

from hashlib import sha256
import json
from pathlib import Path
import struct


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = P06 / "actual-image-curvature-fourform-grade8-full47-source-manifest-v1.json"
AUDIT = P06 / "actual-image-curvature-fourform-grade8-full47-source-manifest-independent-v1.json"
OUT = P06 / "actual-image-curvature-fourform-grade8-full47-assembly-i64-preflight-v1.json"
LIMIT = (1 << 63) - 1


def sha(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert not OUT.exists()
    manifest, audit = (json.loads(path.read_text()) for path in (MANIFEST, AUDIT))
    assert manifest["passed"] and audit["passed"] and len(manifest["entries"]) == 47
    rev = [int(f"{i:016b}"[::-1], 2) for i in range(65536)]
    rows = []
    for index, entry in enumerate(manifest["entries"]):
        path = ROOT / entry["payload"]
        blob = path.read_bytes()
        assert sha256(blob).hexdigest() == entry["payload_sha256"]
        assert blob[:8] == b"P06PSGH1"
        count, = struct.unpack_from("<I", blob, 8)
        assert count == entry["terms"] and len(blob) == 12 + count * 12 and count <= 500000
        previous = -1
        atomic_abs_sum = mapped_contributions = max_increment = max_source = 0
        for offset in range(12, len(blob), 12):
            mask, coefficient = struct.unpack_from("<Iq", blob, offset)
            assert mask > previous and mask.bit_count() == entry["formal_degree"] and coefficient
            previous = mask
            low = mask & 65535
            high_reversed = rev[mask >> 16]
            ann = high_reversed & ~low & 65535
            # theta_map bit-reverses the original mask. The PBW term has
            # |scale| = 2^popcount(ann), and contributes to a given cell
            # at most once, regardless of atomic scheduling order.
            increment = abs(coefficient) << ann.bit_count()
            atomic_abs_sum += increment
            mapped_contributions += 1 << (16 - (high_reversed ^ low).bit_count())
            max_increment = max(max_increment, increment)
            max_source = max(max_source, abs(coefficient))
        assert atomic_abs_sum < LIMIT and max_source < 20000000
        rows.append({"index": index, "source": entry["payload"],
                     "payload_sha256": entry["payload_sha256"],
                     "terms": count, "formal_degree": entry["formal_degree"],
                     "max_source_abs": max_source,
                     "max_one_atomic_abs": max_increment,
                     "per_cell_order_independent_abs_bound": atomic_abs_sum,
                     "mapped_atomic_contributions": mapped_contributions})
        print(index, count, atomic_abs_sum, mapped_contributions, flush=True)
    report = {
        "schema": "p06-grade8-full47-assembly-i64-preflight-v1",
        "passed": True,
        "all47_assembly_atomic_accumulations_i64_safe_in_any_order": True,
        "max_per_cell_abs_bound": max(row["per_cell_order_independent_abs_bound"] for row in rows),
        "max_mapped_atomic_contributions": max(row["mapped_atomic_contributions"] for row in rows),
        "source_abs_cap": 20000000,
        "i64_limit": LIMIT,
        "entries": rows,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (MANIFEST, AUDIT)},
        "scope": "Exact prelaunch bound for PBW H/B assembly only. The image and membership product bound from the conservative prelaunch source sum exceeds i64 for some channels, so they must not run until actual assembled maxH is measured and the CUDA fail-closed product guards pass. No C/Fhat rank or selector claim.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT), flush=True)


if __name__ == "__main__":
    main()
