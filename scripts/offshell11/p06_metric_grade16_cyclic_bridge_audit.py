#!/usr/bin/env python3
"""Audit null radical degree using the exact 32-label cyclic-top map."""

from __future__ import annotations

import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np

from p06_psi_q2_hom_inventory import SOURCE, decompose, sym_weights, tensor


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-metric-grade16-cyclic-bridge-audit.json"
A3 = BASE / "actual-image-a3-grade16-null-selector-parity.json"
INVALID = BASE / "actual-image-metric-grade16-corrected-low-n-inventory.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
BRIDGE = ROOT / "docs/constrained-construction-regular-cyclic-source-bridge-independent-audit-20260913.md"
THEOREM = ROOT / "docs/constrained-construction-polynomial-metric-retention-finite-no-go-proof-20260913.md"
ZERO = (0, 0, 0, 0, 0)
FULL = (1 << 32) - 1


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def reverse32(mask: int) -> int:
    return int(f"{mask:032b}"[::-1], 2)


def formal_radical(theta_mask: int) -> int:
    # Exact cyclic bridge: theta mask = complement(bit_reverse(formal I)).
    formal_mask = reverse32(FULL ^ theta_mask)
    return (formal_mask & 65535).bit_count()


def fixture(level: int) -> Counter[str]:
    lines = SOURCE.read_text().split('const LOWER_LEVEL_FIXTURES: [&str; 17] = [', 1)[1].split('];', 1)[0].strip().splitlines()
    assert len(lines) == 17
    out = Counter()
    for token in lines[32 - level].strip().strip(',').strip('"').split():
        if '*' in token:
            count, label = token.split('*', 1)
            out[label] += int(count)
        else:
            out[token] += 1
    return out


def main() -> None:
    gb = GAMMA.read_bytes()
    assert gb[:8] == b"SQPGATE1"
    gamma = np.frombuffer(gb, dtype="<i2", count=11 * 32 * 32, offset=72).reshape(11, 32, 32)
    # In the pinned null frame Gamma(v1) has image exactly first-half E.
    assert np.count_nonzero(gamma[1]) == 16
    assert np.array_equal(gamma[1, :16, 16:], np.eye(16, dtype=np.int16))
    assert not np.any(gamma[1, :16, :16])
    assert not np.any(gamma[1, 16:, :])

    a3 = json.loads(A3.read_text())
    assert a3["passed"] and a3["theta16_occupancy"] == [8, 8]
    assert a3["theta18_occupancy"] == [10, 8]
    assert a3["constant_null_radical_degree"] == [8, 8]
    assert a3["deformation_q1_s1_radical_degree"] == 6
    canaries = []
    for label, first, second, expected in (("A3_q0", 8, 8, 8), ("A3_q1_constant", 10, 8, 8), ("A3_q1_opposite_momentum", 8, 10, 6)):
        theta_mask = (1 << first) - 1 | (((1 << second) - 1) << 16)
        actual = formal_radical(theta_mask)
        assert actual == expected == 16 - second
        canaries.append({"label": label, "theta_occupancy": [first, second], "formal_radical_degree": actual})

    h = sym_weights(2)
    h[ZERO] -= 1
    assert sum(h.values()) == 65 and decompose(h) == {"20000": 1}
    grade16 = []
    for d in range(9):
        n = 16 + 2 * d
        first, second = 8 + 2 * d, 8
        if first > 16:
            assert d > 4
            grade16.append({"momentum_degree": d, "theta_level": n, "transverse_null_evaluation": "zero by boost bound"})
            continue
        theta_mask = (1 << first) - 1 | (((1 << second) - 1) << 16)
        assert theta_mask.bit_count() == n
        assert formal_radical(theta_mask) == 8 == (32 - n) // 2 + d
        grade16.append({"momentum_degree": d, "theta_level": n, "theta_occupancy": [first, second], "formal_radical_degree": 8})

    low_n = []
    expected = {0: {}, 1: {}, 2: {30: {"00000": 1}, 32: {"00000": 1}}, 3: {}}
    for d in range(4):
        source = decompose(tensor(sym_weights(d), h))
        channels = {}
        for n in range(26 + 2 * d, 33, 2):
            target = fixture(n)
            common = {label: source[label] * target[label] for label in source.keys() & target.keys()}
            if common:
                channels[n] = common
        assert channels == expected[d]
        low_n.append({"momentum_degree": d, "channels": channels})

    invalid = json.loads(INVALID.read_text())
    assert invalid["passed"] and invalid["grade16_rows"][1]["formal_radical_degree"] == 6
    report = {
        "schema": "p06-metric-grade16-cyclic-bridge-audit-v1",
        "passed": True,
        "bridge_rule": "theta mask = complement(bit_reverse(formal mask)), with a nonzero signed phase. Formal radical E=im Gamma(v1) is labels0..15. Therefore formal N=16 minus theta second-half occupancy, not first-half occupancy.",
        "gamma_v1_nonzero_block": "rows0..15, columns16..31, identity16",
        "a3_canaries": canaries,
        "metric_grade16": grade16,
        "metric_low_n_channels": low_n,
        "low_n_scalar_boundary": "The only N<=3 Lorentz type is scalar at d2 theta30 and theta32, both proportional to p^a p^b h_ab and zero on transverse null h. This reproduces the prior low-N inventory; no new q3 theta22 unit channel exists at grade16 because its actual formal N is8.",
        "invalid_receipt": {"path": str(INVALID.relative_to(ROOT)), "sha256": sha(INVALID), "status": "superseded and false: it used theta first-half complement as formal radical N and reported 8,6,4,2,0"},
        "scope": "Exact 32-label variance and character audit of the disputed N formula. It restores the prior metric valuation premise, but is not a fresh independent replay of every scalar-image-row or source-constraint computation and does not assert a universal no-go outside the declared metric parent.",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in (SOURCE, A3, GAMMA, BRIDGE, THEOREM)},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
