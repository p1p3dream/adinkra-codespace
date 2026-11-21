#!/usr/bin/env python3
"""Exact modular certificate for the Spin10 hull of the P04 pair-00 image."""

from __future__ import annotations

import hashlib
import json
from itertools import combinations
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
FACTOR = ROOT / "results/direct_splitting_p04_pair00_minimal_slice_factor_20261031/receipt.json"
ADAPTER = ROOT / "docs/11d-offshell-work/P04/charge-channels-20261030/clifford-adapter.bin"
OUT = ROOT / "results/direct_splitting_p04_pair00_spin10_hull_20261031/receipt.json"
FACTOR_SHA = "6c51d8baf427d242690a1afe2a932b6c9a358a136ffd4eea11ffb338056dff66"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def compose(left: list[tuple[int, int]], right: list[tuple[int, int]]) -> list[tuple[int, int]]:
    return [(left[t][0], left[t][1] * z) for t, z in right]


def actions() -> list[list[tuple[int, int]]]:
    blob = ADAPTER.read_bytes()
    assert blob[:8] == b"P04ADP1\0" and len(blob) == 35371
    gamma = []
    for a in range(11):
        g = []
        for s in range(32):
            t, z = blob[8 + 64 * a + 2 * s:8 + 64 * a + 2 * s + 2]
            if t >= 128:
                t -= 256
            if z >= 128:
                z -= 256
            g.append((t, z))
        assert sorted(t for t, _ in g) == list(range(32))
        assert all(abs(z) == 1 for _, z in g)
        gamma.append(g)
    identity = [(s, 1) for s in range(32)]
    for a, g in enumerate(gamma):
        assert compose(g, g) == [(s, -1 if a == 0 else 1) for s in range(32)]
        for b in range(a):
            ab = compose(g, gamma[b])
            ba = compose(gamma[b], g)
            assert all(ab[s][0] == ba[s][0] and ab[s][1] == -ba[s][1]
                       for s in range(32))
    assert compose(identity, identity) == identity
    return gamma


def trace_covariance(gamma: list[list[tuple[int, int]]]) -> int:
    checks = 0
    for a, b in combinations(range(1, 11), 2):
        word = compose(gamma[a], gamma[b])
        for c in range(1, 11):
            for s in range(32):
                left = [0] * 32
                t, z = word[s]
                u, w = gamma[c][t]
                left[u] += z * w
                if c == a:
                    u, w = gamma[b][s]
                    left[u] -= 2 * w
                if c == b:
                    u, w = gamma[a][s]
                    left[u] += 2 * w
                t, z = gamma[c][s]
                u, w = word[t]
                assert left[u] == z * w
                assert all(value == 0 for i, value in enumerate(left) if i != u)
                checks += 32
    # Mutating the vector action sign destroys gamma-trace covariance.
    a, b, s = 1, 2, 0
    word = compose(gamma[a], gamma[b])
    t, z = word[s]
    u, w = gamma[a][t]
    mutant = [0] * 32
    mutant[u] += z * w
    u, w = gamma[b][s]
    mutant[u] += 2 * w  # wrong sign; correct coefficient is -2
    t, z = gamma[a][s]
    u, w = word[t]
    mutant[u] -= z * w
    assert any(mutant)
    return checks


def apply_generator(v: np.ndarray, a: int, b: int,
                    word: list[tuple[int, int]]) -> np.ndarray:
    x = v.reshape(10, 32)
    out = np.zeros((10, 32), dtype=np.int64)
    out[b - 1] -= 2 * x[a - 1]
    out[a - 1] += 2 * x[b - 1]
    for s, (t, z) in enumerate(word):
        out[:, t] += z * x[:, s]
    return out.reshape(320)


def hull_rank(columns: np.ndarray, gamma: list[list[tuple[int, int]]],
              prime: int) -> tuple[int, int, int]:
    basis: dict[int, np.ndarray] = {}
    queue: list[np.ndarray] = []

    def add(v: np.ndarray) -> bool:
        w = v.copy() % prime
        for pivot in sorted(basis):
            row = basis[pivot]
            if w[pivot]:
                w = (w - int(w[pivot]) * row) % prime
        nz = np.flatnonzero(w)
        if not len(nz):
            return False
        pivot = int(nz[0])
        w = (w * pow(int(w[pivot]), -1, prime)) % prime
        basis[pivot] = w
        queue.append(w)
        return True

    for v in columns:
        assert add(v)
    assert len(basis) == 145
    initial = len(basis)
    generators = [(a, b, compose(gamma[a], gamma[b]))
                  for a, b in combinations(range(1, 11), 2)]
    used = 0
    cursor = 0
    while cursor < len(queue) and len(basis) < 320:
        v = queue[cursor]
        cursor += 1
        for a, b, word in generators:
            used += 1
            add(apply_generator(v, a, b, word))
            if len(basis) == 320:
                break
    assert len(basis) == 320
    return initial, len(basis), used


def main() -> None:
    assert sha(FACTOR) == FACTOR_SHA
    f = json.loads(FACTOR.read_text())
    assert f["passed"] and f["A_shape"] == [320, 145]
    gamma = actions()
    covariance_checks = trace_covariance(gamma)
    columns = np.zeros((145, 320), dtype=np.int64)
    for row, mid, value in f["A_terms_row_mid_integer"]:
        columns[mid, row] = value
    ranks = {}
    for prime in (65521, 65519):
        initial, final, used = hull_rank(columns, gamma, prime)
        ranks[str(prime)] = {"initial": initial, "Spin10_hull": final,
                             "generator_applications_before_full_rank": used}
    result = {
        "passed": True,
        "scope": "Spin10-stable hull of pair (0,0), p=e0, frozen P04 defect image in transverse vector-spinor320; not a global auxiliary map",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in (FACTOR, ADAPTER)},
        "gamma_clifford_signature": [-1] + [1] * 10,
        "exact_gamma_trace_covariance_entries": covariance_checks,
        "wrong_vector_sign_mutation_detected": True,
        "modular_ranks": ranks,
        "rational_hull_dimension": 320,
        "irreducible_content": ["16+", "16-", "144+", "144-"],
        "conclusion": "A covariant output submodule of the old transverse320 that contains this fixed-pair defect image must be the full320. This is not a bound on arbitrary auxiliary dimensions or a global 32-charge factorization."
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(OUT, ranks)


if __name__ == "__main__":
    main()
