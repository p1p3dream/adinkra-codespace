#!/usr/bin/env python3
"""Independent local-pair exterior filter for later A-line radial blocks."""

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-a-line-later-jets-independent-v1.json"
NAMES = ("q2-theta18-00010", "q4-theta22-00010",
         "q6-theta26-00010", "q8-theta30-00010")
TARGETS = ((8, 10, 12, 14), (6, 8, 10), (4, 6), (2,))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    blob = path.read_bytes()
    assert blob[:8] == b"P06F14I1"
    count = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12 * count
    return dict(struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(count))


def canonical_sign(radical, active):
    inversions = sum(((active >> i) & 1) * (radical >> (i + 1)).bit_count()
                     for i in range(16))
    return -1 if inversions & 1 else 1


def transform(formal, local, targets):
    groups = defaultdict(dict)
    degree = next(iter(formal)).bit_count()
    assert all(mask.bit_count() == degree for mask in formal)
    for mask, value in formal.items():
        radical, active = mask & 65535, mask >> 16
        occupied, doubled = radical | active, radical & active
        singles = [i for i in range(16) if (occupied ^ doubled) >> i & 1]
        packed = sum(((active >> i) & 1) << j for j, i in enumerate(singles))
        groups[(occupied, doubled)][packed] = canonical_sign(radical, active) * value
    counts = {n: 0 for n in targets}
    first = {n: None for n in targets}
    for (occupied, doubled), entries in groups.items():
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
            if not value:
                continue
            radical_degree = doubled.bit_count() + len(singles) - packed.bit_count()
            if radical_degree not in counts:
                continue
            radical = active = doubled
            for j, i in enumerate(singles):
                if packed >> j & 1:
                    active |= 1 << i
                else:
                    radical |= 1 << i
            mask = radical | (active << 16)
            value *= factor * canonical_sign(radical, active)
            counts[radical_degree] += 1
            if first[radical_degree] is None or mask < first[radical_degree][0]:
                first[radical_degree] = (mask, value)
    return len(groups), counts, first


def main():
    blob = GAMMA.read_bytes()
    assert blob[:8] == b"SQPGATE1"
    gamma = np.frombuffer(blob, dtype="<i2", count=11 * 32 * 32, offset=72).astype(np.int64).reshape(11, 32, 32)
    inverse = np.eye(32, dtype=np.int64) - gamma[0] @ (gamma[1] + gamma[6])
    local = [(int(inverse[i, i]), int(inverse[i, 16 + i]),
              int(inverse[16 + i, i]), int(inverse[16 + i, 16 + i]))
             for i in range(16)]
    assert all(a * d - b * c == 2 for a, b, c, d in local)
    entries = []
    for name, targets in zip(NAMES, TARGETS):
        path = BASE / f"actual-image-curvature-fourform-grade14-{name}-common-formal.bin"
        formal = read(path)
        groups, counts, first = transform(formal, local, targets)
        assert counts[targets[0]] > 0
        assert all(counts[n] == 0 for n in targets[1:]), (name, counts)
        entries.append({"name": name, "formal_support": len(formal),
                        "formal_degree": next(iter(formal)).bit_count(),
                        "local_pair_groups": groups, "radical_support_counts": counts,
                        "first_nonzero_cells": {str(n): list(value) if value else None
                                                for n, value in first.items()},
                        "formal_sha256": sha(path)})
    report = {
        "schema": "p06-grade10-h12-a-line-later-jets-independent-v1",
        "passed": True,
        "entries": entries,
        "gamma_sha256": sha(GAMMA),
        "scope": "Independent local-pair inverse exterior rotor on the four archived geometric formal source blocks. Their first h12 radial filters are nonzero, while all individually admissible later h16/h20/h24 filters vanish exactly. This does not test the full nine-coordinate line's h10 target, h11 correction, or other source directions.",
    }
    assert not OUT.exists()
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
