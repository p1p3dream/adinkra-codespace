#!/usr/bin/env python3
"""Independent local-pair forward unit rotor for grade10 h14 source index4."""

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

from p06_grade10_h12_full21_row0_2_dual_independent_v1 import formal_source, transform


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = BASE / "actual-image-curvature-fourform-grade10-full38-source-manifest.json"
JET = BASE / "actual-image-curvature-fourform-grade10-h14-actual-source-jets-on-h12-kernel-v1.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OUT = BASE / "actual-image-curvature-fourform-grade10-h14-idx4-factorized-unit-v1.json"
UNIT = BASE / "actual-image-curvature-fourform-grade10-h14-idx4-factorized-unit-v1.bin"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def signed_order(radical, active):
    return -1 if sum(((active >> i) & 1) * (radical >> (i + 1)).bit_count()
                     for i in range(16)) & 1 else 1


def main():
    assert not OUT.exists() and not UNIT.exists()
    manifest, jets = [json.loads(path.read_text()) for path in (MANIFEST, JET)]
    assert manifest["passed"] and jets["passed"]
    item = manifest["ordered_columns"][4]
    degree = item["formal_degree"]
    entry = next(x for x in jets["active_h14_sources"] if x["source_index"] == 4)
    gb = GAMMA.read_bytes()
    gamma = np.frombuffer(gb, dtype="<i2", count=11 * 32 * 32, offset=72).astype(np.int64).reshape(11, 32, 32)
    h = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    local = [(int(h[i, i]), int(h[i, 16 + i]), int(h[16 + i, i]), int(h[16 + i, 16 + i]))
             for i in range(16)]
    assert all(a * d - b * c == 2 for a, b, c, d in local)
    formal = formal_source(item)
    split = transform(formal, [(a, c, b, d) for a, b, c, d in local], 10)
    assert all(value % 2 == 0 for value in split.values())
    split = {mask: value // 2 for mask, value in split.items() if value}
    assert len(split) == entry["filtered_split_support"] == 155196
    digest = hashlib.sha256()
    for mask, value in sorted(split.items()):
        digest.update(struct.pack("<Iq", mask, value))
    assert digest.hexdigest() == entry["split_sha256"]
    groups = defaultdict(dict)
    for mask, value in split.items():
        radical, active = mask & 65535, mask >> 16
        occupied, doubled = radical | active, radical & active
        singles = [i for i in range(16) if (occupied ^ doubled) >> i & 1]
        packed = sum(((active >> i) & 1) << j for j, i in enumerate(singles))
        key = (occupied, doubled)
        groups[key][packed] = groups[key].get(packed, 0) + signed_order(radical, active) * value
    print("groups", len(groups), flush=True)
    unit = {}
    divisor = 1 << (degree // 2)
    for group_index, ((occupied, doubled), entries) in enumerate(groups.items()):
        singles = [i for i in range(16) if (occupied ^ doubled) >> i & 1]
        vec = [entries.get(bits, 0) for bits in range(1 << len(singles))]
        for j, i in enumerate(singles):
            a, b, c, d = local[i]
            bit = 1 << j
            for base in range(len(vec)):
                if base & bit:
                    continue
                x, y = vec[base], vec[base | bit]
                vec[base], vec[base | bit] = a * x + b * y, c * x + d * y
        factor = 1 << doubled.bit_count()
        for packed, value in enumerate(vec):
            value *= factor
            if not value:
                continue
            assert value % divisor == 0
            value //= divisor
            radical = active = doubled
            for j, i in enumerate(singles):
                if packed >> j & 1:
                    active |= 1 << i
                else:
                    radical |= 1 << i
            mask = radical | (active << 16)
            assert mask not in unit
            unit[mask] = signed_order(radical, active) * value
        if group_index % 10000 == 0:
            print("group", group_index, "unit", len(unit), flush=True)
    assert all(-(1 << 63) <= value < (1 << 63) for value in unit.values())
    UNIT.write_bytes(b"P06F14O1" + struct.pack("<I", len(unit)) + b"".join(
        struct.pack("<Iq", mask, value) for mask, value in sorted(unit.items())))
    report = {
        "schema": "p06-grade10-h14-idx4-factorized-unit-v1",
        "passed": True,
        "source_index": 4,
        "split_support": len(split),
        "local_pair_groups": len(groups),
        "unit_support": len(unit),
        "max_unit_absolute_coefficient": max(map(abs, unit.values())),
        "unit_payload": str(UNIT.relative_to(ROOT)),
        "unit_payload_sha256": sha(UNIT),
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (MANIFEST, JET, GAMMA)},
        "scope": "Independent local-pair forward exterior rotor on one grade10 h14 source index4. Full split and unit coefficient dictionaries are exact; no Fhat target or ambient selector claim.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
