#!/usr/bin/env python3
"""Independent inverse-rotor canaries for the h12 A-only nonnull source line."""

import hashlib
import json
import struct
from fractions import Fraction as Q
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
JETS = BASE / "actual-image-curvature-fourform-grade14-h10-six-source-filtered-jets.json"
COPIES = BASE / "actual-image-curvature-fourform-grade14-q2-theta18-00010-copies.json"
LINE = BASE / "actual-image-curvature-fourform-grade10-h12-source-guided-independent-audit-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-a-line-split-jet-independent-audit-v1.json"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def read(path, magic):
    b = path.read_bytes()
    assert b[:8] == magic
    n = struct.unpack_from("<I", b, 8)[0]
    assert len(b) == 12 + 12 * n
    return dict(struct.unpack_from("<Iq", b, 12 + 12 * i) for i in range(n))


def transpose_cell(target, formal, row_options):
    # Exterior transpose: expand each selected output bit into the two input
    # positions of the inverse spinor rotor, with exact wedge reorder signs.
    states = {0: 1}
    for j in range(32):
        if not target >> j & 1:
            continue
        next_states = {}
        for mask, value in states.items():
            for i, coefficient in row_options[j]:
                if mask >> i & 1:
                    continue
                out = mask | (1 << i)
                sign = -1 if (mask >> (i + 1)).bit_count() & 1 else 1
                next_states[out] = next_states.get(out, 0) + value * coefficient * sign
        states = {m: c for m, c in next_states.items() if c}
    return sum(value * formal.get(mask, 0) for mask, value in states.items())


def main():
    jets = json.loads(JETS.read_text())
    copies = json.loads(COPIES.read_text())
    line = json.loads(LINE.read_text())
    assert jets["passed"] and copies["passed"] and line["passed"]
    assert copies["geometric_equals_factor_times_copy2"] == -8
    gb = GAMMA.read_bytes()
    assert gb[:8] == b"SQPGATE1"
    gamma = np.frombuffer(gb, dtype="<i2", count=11 * 32 * 32, offset=72).astype(np.int64).reshape(11, 32, 32)
    H = np.eye(32, dtype=np.int64) - gamma[0] @ (gamma[1] + gamma[6])
    options = [[(i, int(H[j, i])) for i in range(32) if H[j, i]] for j in range(32)]
    assert all(len(opt) == 2 for opt in options)
    assert all(sum(i < 16 for i, _ in opt) == 1 for opt in options)
    selected = [jets["entries"][i] for i in (0, 3, 4, 5)]
    expected_degrees = [8, 6, 4, 2]
    coefficients = [Q(1125, 728) / -8, Q(10125, 1456), Q(-111375, 364), Q(37125)]
    results = []
    total_support = 0
    for entry, degree, coefficient in zip(selected, expected_degrees, coefficients):
        name = entry["name"]
        formal_path = BASE / f"actual-image-curvature-fourform-grade14-{name}-common-formal.bin"
        split_path = ROOT / entry["payload"]
        assert sha(formal_path) == entry["formal_sha256"]
        assert sha(split_path) == entry["payload_sha256"]
        formal = read(formal_path, b"P06F14I1")
        split = read(split_path, b"P06H14J1")
        assert len(split) == entry["split_h10_terms"]
        assert all((mask & 65535).bit_count() == degree for mask in split)
        masks = sorted(split)
        sample = sorted(set(masks[i] for i in (0, len(masks) // 7, len(masks) // 2,
                                               6 * len(masks) // 7, len(masks) - 1)))
        for mask in sample:
            raw = transpose_cell(mask, formal, options)
            assert raw == 2 * split[mask], (name, mask, raw, split[mask])
        first = masks[0]
        assert coefficient * split[first]
        total_support += len(split)
        results.append({"source_name": name, "radical_degree": degree,
                        "split_support": len(split), "formal_support": len(formal),
                        "line_coefficient_on_archived_source": str(coefficient),
                        "first_split_cell": [first, split[first]],
                        "first_weighted_cell": str(coefficient * split[first]),
                        "transpose_rotor_canaries": len(sample),
                        "formal_sha256": sha(formal_path), "split_sha256": sha(split_path)})
    assert total_support == 4096
    report = {
        "schema": "p06-grade10-h12-a-line-split-jet-independent-audit-v1",
        "passed": True, "combined_split_support": total_support,
        "source_blocks": results,
        "no_cross_degree_cancellation": True,
        "A_only_h12_actual_split_jet_nonzero": True,
        "bindings": {str(p.relative_to(ROOT)): sha(p) for p in (GAMMA, JETS, COPIES, LINE)},
        "scope": "Independent local-pair inverse exterior rotor canaries on the four nonzero inherited A-only h12 source blocks, with exact /2 common-parameter normalization and geometric copy2 factor -8. Their radical degrees 8/6/4/2 are distinct, and all 4096 saved split cells have nonzero line coefficients, so the A-only actual split-radical jet is nonzero. Five deterministic cells per block are recomputed from formal source; full all-mask rotor output and Fhat target remain separate.",
    }
    assert not OUT.exists()
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
