#!/usr/bin/env python3
"""Exact nonzero Spin(9)-vector source in the radical-degree-two Morita block."""

from __future__ import annotations

import hashlib
import itertools
import json
import struct
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
FRAME = ROOT / "results/direct_splitting_grade14_frame_join_20261031/receipt.json"
OUT = ROOT / "results/direct_splitting_grade14_canonical_k9n2_20261031/receipt.json"
GAMMA_SHA = "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b"
FRAME_SHA = "c7ed51f46e0abed88ce536a21259881e36e5bd31fa2a9b8526e85c351ea62d26"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def mul(a: list[list[int]], b: list[list[int]]) -> list[list[int]]:
    n = len(a)
    return [[sum(a[i][k] * b[k][j] for k in range(n)) for j in range(n)] for i in range(n)]


def rank_mod(a: list[list[int]], p: int) -> int:
    a = [[x % p for x in row] for row in a]
    m, n = len(a), len(a[0])
    r = 0
    for c in range(n):
        pivot = next((i for i in range(r, m) if a[i][c]), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        inv = pow(a[r][c], -1, p)
        for i in range(r + 1, m):
            q = a[i][c] * inv % p
            if q:
                for j in range(c + 1, n):
                    a[i][j] = (a[i][j] - q * a[r][j]) % p
                a[i][c] = 0
        r += 1
    return r


def main() -> None:
    if sha(GAMMA) != GAMMA_SHA or sha(FRAME) != FRAME_SHA:
        raise AssertionError("input drift")
    blob = GAMMA.read_bytes()
    if blob[:8] != b"SQPGATE1":
        raise AssertionError("gamma magic")
    flat = struct.unpack_from("<11264h", blob, 72)
    gamma = [[[flat[1024 * v + 32 * a + b] for b in range(32)] for a in range(32)]
             for v in range(11)]
    # Screen basis (z, v2+w2, v2-w2, ..., v5+w5, v5-w5).
    screen = [(0,)]
    signs = [1]
    for i in range(2, 6):
        screen.extend(((i, i + 5), (i, -(i + 5))))
        signs.extend((1, -1))
    e = []
    for entry in screen:
        if len(entry) == 1:
            e.append(gamma[entry[0]])
        else:
            pos, signed = entry
            other, s = abs(signed), 1 if signed > 0 else -1
            e.append([[gamma[pos][a][b] + s * gamma[other][a][b] for b in range(32)]
                      for a in range(32)])
    clifford_checks = 0
    for i in range(9):
        for j in range(9):
            ab, ba = mul(e[i], e[j]), mul(e[j], e[i])
            for a in range(32):
                for b in range(32):
                    expected = 2 * signs[i] if i == j and a == b else 0
                    if ab[a][b] + ba[a][b] != expected:
                        raise AssertionError("screen Clifford relation")
                    clifford_checks += 1
    # C Gamma(w1) is the invariant bilinear on the radical label half.
    charge = [[0] * 32 for _ in range(32)]
    for a in range(32):
        charge[a][31 - a] = -1 if (a & 21).bit_count() & 1 else 1
    metric = mul(charge, gamma[6])
    h = [row[:16] for row in metric[:16]]
    if any(metric[a][b] for a in range(16) for b in range(16, 32)):
        raise AssertionError("radical form not block diagonal")
    if any(h[a][b] != h[b][a] for a in range(16) for b in range(16)):
        raise AssertionError("radical form not symmetric")
    hh = mul(h, h)
    if any(hh[a][b] != int(a == b) for a in range(16) for b in range(16)):
        raise AssertionError("radical form not involutive")
    pairs = list(itertools.combinations(range(9), 2))
    bivectors = []
    spin_doubles = []
    spin_variance_checks = 0
    for i, j in pairs:
        product = mul(e[i], e[j])
        if any(product[a][b] for a in range(16) for b in range(16, 32)):
            raise AssertionError("screen spin action mixes null spinor halves")
        # 2 Sigma_ij = Gamma_i Gamma_j.  Its raised skew tensor is
        # 2 B_ij = (Gamma_i Gamma_j)|_rad H^{-1}; H^{-1}=H here.
        sigma2 = [row[:16] for row in product[:16]]
        spin_doubles.append(sigma2)
        skew2 = mul(sigma2, h)
        for a in range(16):
            for b in range(16):
                if skew2[a][b] != -skew2[b][a]:
                    raise AssertionError("bivector spinor tensor not skew")
                spin_variance_checks += 1
        bivectors.append(skew2)
    flat_bivectors = [[bivectors[col][a][b] for col in range(36)]
                       for a, b in itertools.combinations(range(16), 2)]
    ranks = {str(p): rank_mod(flat_bivectors, p) for p in (65521, 1_000_000_007)}
    if any(rank != 36 for rank in ranks.values()):
        raise AssertionError("radical 36 rank defect")

    # c_i in 84 tensor Lambda^2(16), with each 84 basis indexed by
    # increasing screen triples.  Rational factor 1/2 in Sigma is
    # intentionally omitted because only a nonzero generator is needed.
    triples = list(itertools.combinations(range(9), 3))
    triple_index = {triple: q for q, triple in enumerate(triples)}
    basis = []
    for i in range(9):
        source = {}
        for j, k in pairs:
            if i in (j, k):
                continue
            order = (i, j, k)
            inversions = sum(order[a] > order[b] for a in range(3) for b in range(a + 1, 3))
            t = triple_index[tuple(sorted(order))]
            # Raise both two-form indices in the diagonal screen metric.
            factor = (-1 if inversions & 1 else 1) * signs[j] * signs[k]
            biv = bivectors[pairs.index((j, k))]
            for a in range(16):
                for b in range(a + 1, 16):
                    value = factor * biv[a][b]
                    if value:
                        key = (t, a, b)
                        source[key] = source.get(key, 0) + value
        source = {k: v for k, v in source.items() if v}
        if not source:
            raise AssertionError("canonical K9N2 vector vanished")
        basis.append(source)
    # Disjoint 3-form support already makes the nine columns independent;
    # verify that fact at two exact primes rather than relying on prose.
    keys = sorted(set().union(*(set(b) for b in basis)))
    matrix = [[basis[i].get(key, 0) for i in range(9)] for key in keys]
    source_ranks = {str(p): rank_mod(matrix, p) for p in (65521, 1_000_000_007)}
    if any(rank != 9 for rank in source_ranks.values()):
        raise AssertionError("canonical K9N2 source rank defect")

    # Check all 36 Lie generators on all nine columns.  Work with twice
    # the spinor action to retain integer arithmetic throughout.
    def wedge2(out: dict, t: int, a: int, b: int, value: int) -> None:
        if a == b or not value:
            return
        if a > b:
            a, b, value = b, a, -value
        key = (t, a, b)
        out[key] = out.get(key, 0) + value

    equivariance_checks = 0
    for g, (r, s) in enumerate(pairs):
        spin = spin_doubles[g]
        for i, old in enumerate(basis):
            transformed: dict[tuple[int, int, int], int] = {}
            for (t, a, b), value in old.items():
                triple = triples[t]
                for slot, k in enumerate(triple):
                    if k == s:
                        target, coeff = r, signs[s]
                    elif k == r:
                        target, coeff = s, -signs[r]
                    else:
                        continue
                    changed = list(triple)
                    changed[slot] = target
                    if len(set(changed)) < 3:
                        continue
                    inv = sum(changed[x] > changed[y] for x in range(3) for y in range(x + 1, 3))
                    tt = triple_index[tuple(sorted(changed))]
                    wedge2(transformed, tt, a, b, 2 * value * coeff * (-1 if inv & 1 else 1))
                for x in range(16):
                    wedge2(transformed, t, x, b, value * spin[x][a])
                    wedge2(transformed, t, a, x, value * spin[x][b])
            transformed = {key: value for key, value in transformed.items() if value}
            expected = {}
            if i == s:
                expected = {key: 2 * signs[s] * value for key, value in basis[r].items()}
            elif i == r:
                expected = {key: -2 * signs[r] * value for key, value in basis[s].items()}
            if transformed != expected:
                raise AssertionError(f"canonical vector Lie covariance generator={g} vector={i}")
            equivariance_checks += len(set(transformed) | set(expected))
    payload = {"schema": "direct-splitting-grade14-canonical-k9n2-v1",
               "passed": True, "gamma_sha256": GAMMA_SHA, "frame_sha256": FRAME_SHA,
               "screen_order": ["z", "v2+w2", "v2-w2", "v3+w3", "v3-w3",
                                "v4+w4", "v4-w4", "v5+w5", "v5-w5"],
               "screen_metric_diagonal": signs,
               "clifford_entry_checks": clifford_checks,
               "spinor_skew_entry_checks": spin_variance_checks,
               "radical_bivector_rank_by_prime": ranks,
               "canonical_vector_rank_by_prime": source_ranks,
               "canonical_vector_lie_coordinate_checks": equivariance_checks,
               "nonzero_coordinates_per_vector": [len(x) for x in basis],
               "canonical_vector_0_first_coordinate": list(sorted(basis[0].items())[0][0]) +
                                                      [sorted(basis[0].items())[0][1]],
               "multiplicity_proof": "At N2, Lambda2(16)=36+84 and S_D=44+84|128. Only 84 tensor 36 contains vector9, once, through 3-form/2-form contraction. Other tensor channels vanish by tensor-index parity or symmetry; spinor128 cannot yield tensor9.",
               "boundary": "Constructs a nonzero Morita K9,N2 vector without assuming corrected-null-rotation c_i is nonzero. It does not evaluate L14, Fhat, constraints, or scalar retention."}
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "receipt": str(OUT.relative_to(ROOT)),
                      "radical_36_rank": ranks, "source_9_rank": source_ranks}))


if __name__ == "__main__":
    main()
