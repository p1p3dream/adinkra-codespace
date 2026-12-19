#!/usr/bin/env python3
"""Independent four-irrep projector audit of the P04 transverse hull."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FACTOR = ROOT / "results/direct_splitting_p04_pair00_minimal_slice_factor_20261031/receipt.json"
ADAPTER = ROOT / "docs/11d-offshell-work/P04/charge-channels-20261030/clifford-adapter.bin"
HULL = ROOT / "results/direct_splitting_p04_pair00_spin10_hull_20261031/receipt.json"
OUT = ROOT / "results/direct_splitting_p04_pair00_spin10_hull_20261031/independent_audit.json"
P = 65521


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def act(gamma: list[tuple[int, int]], vector: list[int]) -> list[int]:
    out = [0] * 32
    for source, (target, sign) in enumerate(gamma):
        out[target] = (sign * vector[source]) % P
    return out


def main() -> None:
    factor = json.loads(FACTOR.read_text())
    hull = json.loads(HULL.read_text())
    assert factor["passed"] and hull["passed"]
    blob = ADAPTER.read_bytes()
    assert blob[:8] == b"P04ADP1\0"
    gamma = []
    for a in range(11):
        pairs = []
        for spinor in range(32):
            target, coefficient = blob[8 + 64 * a + 2 * spinor:10 + 64 * a + 2 * spinor]
            pairs.append((target, coefficient - 256 if coefficient >= 128 else coefficient))
        gamma.append(pairs)
    for a, g in enumerate(gamma):
        for spinor in range(32):
            basis = [int(i == spinor) for i in range(32)]
            twice = act(g, act(g, basis))
            assert twice[spinor] == (-1 if a == 0 else 1) % P
            assert sum(bool(x) for x in twice) == 1

    # The spatial gamma-trace projector P16=Gamma_a Gamma^b/10 commutes
    # with Spin10. Gamma_0 supplies the two chiralities over F_65521.
    root_minus_one = next(i for i in range(2, P) if i * i % P == P - 1)
    inv_i = pow(root_minus_one, -1, P)
    inv_2 = pow(2, -1, P)
    inv_10 = pow(10, -1, P)
    columns = [[0] * 320 for _ in range(145)]
    for row, mid, value in factor["A_terms_row_mid_integer"]:
        columns[mid][row] = value % P
    witnesses: dict[str, list[int]] = {}
    for mid, flat in enumerate(columns):
        slots = [flat[32 * a:32 * (a + 1)] for a in range(10)]
        trace = [sum(act(gamma[a + 1], slots[a])[s] for a in range(10)) % P
                 for s in range(32)]
        projected_trace = [[inv_10 * x % P for x in act(gamma[a + 1], trace)]
                           for a in range(10)]
        for sector, block in (("16", projected_trace),
                              ("144", [[(slots[a][s] - projected_trace[a][s]) % P
                                        for s in range(32)] for a in range(10)])):
            for chirality in (-1, 1):
                key = f"{sector}{'+' if chirality == 1 else '-'}"
                for a in range(10):
                    chiral = act(gamma[0], block[a])
                    for s in range(32):
                        value = inv_2 * (block[a][s] + chirality * inv_i * chiral[s]) % P
                        if value and key not in witnesses:
                            witnesses[key] = [mid, a, s, value]
    assert sorted(witnesses) == ["144+", "144-", "16+", "16-"]
    assert all(hull["modular_ranks"][str(prime)]["Spin10_hull"] == 320
               for prime in (65521, 65519))
    result = {
        "schema": "p04-pair00-spin10-hull-independent-projector-audit-v1",
        "passed": True,
        "scope": "Four irreducible Spin10 projections of the frozen pair-00 transverse defect image are nonzero. Multiplicity-free decomposition then forces its invariant hull to be all 320. No auxiliary-dimension or global closure claim.",
        "prime": P,
        "sqrt_minus_one": root_minus_one,
        "nonzero_irrep_projection_witnesses": witnesses,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (FACTOR, ADAPTER, HULL)},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
