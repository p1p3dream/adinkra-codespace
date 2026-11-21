#!/usr/bin/env python3
"""All-cell independent ABI check of three reusable dressed cyclic sources."""

import hashlib
import json
import struct
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
OLD = P06 / "actual-image-curvature-fourform-grade8-payload-availability-v1.json"
CYCLIC = P06 / "actual-image-curvature-fourform-grade16-aux-hook-cyclic.json"
OUT = P06 / "actual-image-curvature-fourform-grade8-dressed-cyclic-reuse-audit-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def reverse(mask):
    out = 0
    for i in range(32):
        if mask & (1 << i):
            out |= 1 << (31-i)
    return out


def sign(i):
    return -1 if (i & 21).bit_count() & 1 else 1


def metric(i):
    return 1 if ((i & 21).bit_count() + i.bit_count()) & 1 else -1


def parse(path, magic):
    blob = path.read_bytes()
    assert blob[:8] == magic
    n = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12*n
    rows = [struct.unpack_from("<Iq", blob, 12+12*i) for i in range(n)]
    assert len({m for m, _ in rows}) == n
    assert rows == sorted(rows)
    return rows


def phase(mask, theta):
    d = 32-theta
    input_mask = (~reverse(mask)) & 0xffffffff
    formal = reverse(input_mask)
    assert mask.bit_count() == theta and input_mask.bit_count() == formal.bit_count() == d
    p = -1 if (theta*(theta-1)//2) & 1 else 1
    for i in range(32):
        if mask & (1 << i):
            p *= sign(i)
    p *= -1 if (sum(i for i in range(32) if formal & (1 << i)) + d*(d+1)//2) & 1 else 1
    for i in range(32):
        if formal & (1 << i):
            p *= sign(i)
    p *= -1 if (d*(d-1)//2) & 1 else 1
    for i in range(32):
        if input_mask & (1 << i):
            p *= metric(i if i < 16 else 31-i)
    return input_mask, p


def main():
    assert not OUT.exists()
    old = json.loads(OLD.read_text())
    producer = json.loads(CYCLIC.read_text())
    assert old["passed"] and producer["passed"] and len(producer["payloads"]) == 3
    targets = {(item["theta"], item["irrep"], item["copy"]): item
               for item in old["entries"] if item["status"] == "positive_requires_cyclic_conversion"}
    assert len(targets) == 3
    records = []
    bindings = {str(OLD.relative_to(ROOT)): sha(OLD),
                str(CYCLIC.relative_to(ROOT)): sha(CYCLIC)}
    for item in producer["payloads"]:
        key = item["theta_degree"], item["label"], item["copy"]
        assert key in targets
        old_item = targets[key]
        positive = ROOT / old_item["payload"]
        cyclic = ROOT / item["payload"]
        assert sha(positive) == old_item["payload_sha256"]
        assert sha(cyclic) == item["payload_sha256"]
        source = parse(positive, b"P06G16L1")
        actual = parse(cyclic, b"P06PSGH1")
        expected = []
        phases = set()
        for mask, value in source:
            target, factor = phase(mask, item["theta_degree"])
            expected.append((target, factor*value))
            phases.add(factor)
        assert sorted(expected) == actual and phases == {-1}
        assert len(source) == item["terms"]
        bindings[str(positive.relative_to(ROOT))] = sha(positive)
        bindings[str(cyclic.relative_to(ROOT))] = sha(cyclic)
        records.append({"theta": key[0], "irrep": key[1], "copy": key[2],
                        "records": len(source), "cyclic_phase": -1,
                        "positive_payload": str(positive.relative_to(ROOT)),
                        "cyclic_payload": str(cyclic.relative_to(ROOT)),
                        "first_cyclic_cell": list(actual[0])})
    assert len(records) == 3
    report = {"schema": "p06-grade8-dressed-cyclic-reuse-audit-v1", "passed": True,
              "records": records, "all_cell_records_checked": sum(x["records"] for x in records),
              "input_sha256": bindings,
              "scope": "Independent all-record positive-to-cyclic sign/complement adapter check and byte identity for three higher-grade dressed spinor candidates. This settles payload ABI only; grade-eight field Clebsch, s dressing, physical normalization, primitive sources, i64/VRAM, GPU C/Fhat and selector remain open."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
