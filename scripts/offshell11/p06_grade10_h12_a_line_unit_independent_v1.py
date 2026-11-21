#!/usr/bin/env python3
"""Independent local-pair forward exterior rotor for the h12 A-only line."""

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
JETS = BASE / "actual-image-curvature-fourform-grade14-h10-six-source-filtered-jets.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-a-line-unit-independent-v1.bin"
RECEIPT = BASE / "actual-image-curvature-fourform-grade10-h12-a-line-unit-independent-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    b = path.read_bytes()
    assert b[:8] == b"P06H14J1"
    n = struct.unpack_from("<I", b, 8)[0]
    assert len(b) == 12 + 12 * n
    return dict(struct.unpack_from("<Iq", b, 12 + 12 * i) for i in range(n))


def main():
    jets = json.loads(JETS.read_text())
    assert jets["passed"]
    gb = GAMMA.read_bytes()
    assert gb[:8] == b"SQPGATE1"
    gamma = np.frombuffer(gb, dtype="<i2", count=11 * 32 * 32, offset=72).astype(np.int64).reshape(11, 32, 32)
    H = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    local = [(int(H[i, i]), int(H[i, 16+i]), int(H[16+i, i]), int(H[16+i, 16+i]))
             for i in range(16)]
    assert all(a*d-b*c == 2 for a,b,c,d in local)
    # Multiply the rational A-only source line by 5824 to obtain integer
    # coefficients on archived geometric/q4/q6/q8 split payloads.
    weights = (-1125, 40500, -1782000, 216216000)
    indices = (0, 3, 4, 5)
    source = defaultdict(int)
    inputs = []
    for index, weight in zip(indices, weights):
        entry = jets["entries"][index]
        path = ROOT / entry["payload"]
        assert sha(path) == entry["payload_sha256"]
        inputs.append(path)
        for mask, value in read(path).items():
            source[mask] += weight * value
    source = {m: v for m, v in source.items() if v}
    assert len(source) == 4096
    groups = defaultdict(dict)
    for mask, value in source.items():
        radical, active = mask & 65535, mask >> 16
        occupied, doubled = radical | active, radical & active
        singles = [i for i in range(16) if (occupied ^ doubled) >> i & 1]
        packed = sum(((active >> i) & 1) << j for j, i in enumerate(singles))
        sign = -1 if sum(((active >> i) & 1) * (radical >> (i + 1)).bit_count()
                         for i in range(16)) & 1 else 1
        key = (occupied, doubled)
        groups[key][packed] = groups[key].get(packed, 0) + sign * value
    unit = {}
    for (occupied, doubled), entries in groups.items():
        singles = [i for i in range(16) if (occupied ^ doubled) >> i & 1]
        vec = [entries.get(bits, 0) for bits in range(1 << len(singles))]
        for j, i in enumerate(singles):
            a,b,c,d = local[i]
            bit = 1 << j
            for base in range(len(vec)):
                if base & bit:
                    continue
                x, y = vec[base], vec[base | bit]
                vec[base], vec[base | bit] = a*x+b*y, c*x+d*y
        factor = 1 << doubled.bit_count()
        for packed, value in enumerate(vec):
            value *= factor
            if not value:
                continue
            radical = active = doubled
            for j, i in enumerate(singles):
                if packed >> j & 1:
                    active |= 1 << i
                else:
                    radical |= 1 << i
            sign = -1 if sum(((active >> i) & 1) * (radical >> (i + 1)).bit_count()
                             for i in range(16)) & 1 else 1
            mask = radical | (active << 16)
            assert mask not in unit
            unit[mask] = sign * value
    assert len(unit) == 16384
    assert all(-(1 << 63) <= value < (1 << 63) for value in unit.values())
    assert not OUT.exists() and not RECEIPT.exists()
    OUT.write_bytes(b"P06H12U1" + struct.pack("<I", len(unit)) +
                    b"".join(struct.pack("<Iq", m, v) for m, v in sorted(unit.items())))
    report = {"schema": "p06-grade10-h12-a-line-unit-independent-v1", "passed": True,
              "common_integer_scale_relative_to_normalized_source": 5824,
              "split_support": len(source), "local_pair_groups": len(groups),
              "unit_support": len(unit), "unit_payload": str(OUT.relative_to(ROOT)),
              "unit_sha256": sha(OUT),
              "split_source_weights": list(weights),
              "bindings": {str(p.relative_to(ROOT)): sha(p) for p in (GAMMA, JETS, *inputs)},
              "scope": "Independent all-cell local-pair forward exterior rotor of the four archived grade14 split sources weighted to the grade10 h12 A-only line by integer scale5824. Exact 4096 split terms map to 16384 unit terms. No Fhat target or ambient h11 correction claim."}
    RECEIPT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(RECEIPT.relative_to(ROOT), sha(RECEIPT))


if __name__ == "__main__":
    main()
