#!/usr/bin/env python3
"""Independent active-word correction and scalar-row audit for the typed A330 seed."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

from p06_curvature_fourform_theta28_scalar_gate import BETA, GAMMA, PREFLIGHT, ROOT, OUT, cf, cp, direct, reverse16, sign, word


OLD = OUT / "actual-image-curvature-fourform-typed-scalar-unit.json"
CURRENT = OUT / "actual-image-curvature-fourform-typed-scalar-unit-v2.json"
RESULT = OUT / "actual-image-curvature-fourform-typed-unit-independent-audit.json"
SOURCE_THEOREM = ROOT / "docs/constrained-construction-two-constraint-image-nonsplit-socle-proof-20261031.md"
CYCLIC = ROOT / "docs/constrained-construction-regular-cyclic-source-bridge-independent-audit-20260913.md"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def wedge(left: int, right: int) -> tuple[int, int]:
    if left & right:
        return 0, 0
    inversions = sum((right & ((1 << bit) - 1)).bit_count() for bit in range(32) if left >> bit & 1)
    return (-1 if inversions & 1 else 1), left | right


def first_nonzero(vector: list[list[int]]) -> list[int] | None:
    for index, (real, imaginary) in enumerate(vector):
        if real or imaginary:
            return [index, real, imaginary]
    return None


def project(terms: dict[int, int], beta: np.ndarray, index: dict[int, int]) -> tuple[list[list[int]], int, int]:
    result = [[0, 0] for _ in range(256)]
    checks = hits = 0
    for mask, coefficient in terms.items():
        radical = mask & 65535
        assert radical.bit_count() == 3
        # A radical right-Q exterior word changes only the radical mask.
        # The active word is exactly the upper half of the formal mask.
        active_word = mask >> 16
        phase = 1
        for bit in range(16):
            if radical >> bit & 1:
                phase *= cp(bit)
        r = index[radical]
        for j in range(256):
            a, row = word(active_word, j)
            b, direct_row = direct(active_word, j)
            assert a == b and (not a or row == direct_row)
            checks += 1
            if not a:
                continue
            value = beta[row ^ 255, r]
            if value[0] or value[1]:
                hits += 1
            factor = coefficient * phase * cf(row) * a
            result[j][0] += factor * int(value[0])
            result[j][1] += factor * int(value[1])
    return result, checks, hits


def main() -> None:
    old = json.loads(OLD.read_text())
    assert old["passed"] and old["word_direct_checks"] == 519680
    current = json.loads(CURRENT.read_text())
    assert current["passed"] and current["schema"].endswith("v2")
    assert current["theta30_three_radical_nonzero_cases"] == 146
    assert current["theta28_two_radical_nonzero_cases"] == 98
    gb = GAMMA.read_bytes()
    assert gb[:8] == b"SQPGATE1"
    gamma = np.frombuffer(gb, dtype="<i2", count=11 * 32 * 32, offset=72).astype(np.int64).reshape(11, 32, 32)
    c = np.zeros((32, 32), dtype=np.int64)
    for a in range(32):
        c[a, 31 - a] = sign(a)
    lower = c @ gamma[1] @ gamma[2] @ gamma[3] @ gamma[4]
    upper = 16 * gamma[6] @ gamma[7] @ gamma[8] @ gamma[9] @ (-c)
    assert np.array_equal(lower, -lower.T) and np.array_equal(upper, -upper.T)
    assert [(a, b, int(lower[a, b])) for a in range(32) for b in range(a + 1, 32) if lower[a, b]] == [(30, 31, 1)]
    assert [(a, b, int(upper[a, b])) for a in range(32) for b in range(a + 1, 32) if upper[a, b]] == [(30, 31, -16)]
    assert sum(int(lower[a, b] * upper[a, b]) for a in range(32) for b in range(a + 1, 32)) == -16

    pre = json.loads(PREFLIGHT.read_text())
    assert pre["word_bad"] == pre["norm_bad"] == 0
    assert pre["beta_coefficients"] == 143360 and pre["beta_replays"] == 1
    bb = BETA.read_bytes()
    assert bb[:8] == b"W22UNIT1" and len(bb) == 2333024
    offset = 8 + 312
    radical_masks = np.frombuffer(bb, dtype="<u4", count=560, offset=offset).tolist()
    offset += 560 * 4
    beta = np.frombuffer(bb, dtype="<i8", count=143360 * 2, offset=offset).reshape(256, 560, 2)
    index = {mask: i for i, mask in enumerate(radical_masks)}
    assert len(index) == 560
    # Recompute the entire ordinary invariant norm, not just one beta entry.
    norm_real = norm_imag = 0
    for j in range(256):
        for r, mask in enumerate(radical_masks):
            partner = index[reverse16(mask)]
            x, y = (int(v) for v in beta[j, r])
            u, v = (int(v) for v in beta[j ^ 255, partner])
            phase = cf(j)
            for bit in range(16):
                if mask >> bit & 1:
                    phase *= cp(bit)
            norm_real += phase * (x * u - y * v)
            norm_imag += phase * (x * v + y * u)
    assert (norm_real, norm_imag) == (7168, 0)

    source30 = {(1 << 30) | (1 << 31): -16}
    source28: dict[int, int] = {}
    for bit in range(16):
        l_pair = (1 << bit) | (1 << (31 - bit))
        phase, mask = wedge(l_pair, next(iter(source30)))
        if phase:
            source28[mask] = sign(bit) * phase * -16
    assert len(source28) == 14
    assert all((mask & 65535).bit_count() == 1 for mask in source28)

    counts = {"theta30": 0, "theta28": 0}
    first: dict[str, object] = {}
    checks = hits = 0
    for radical in radical_masks:
        phase, mask = wedge(radical, next(iter(source30)))
        assert phase == 1
        vector, checked, found = project({mask: -16}, beta, index)
        checks += checked
        hits += found
        if pivot := first_nonzero(vector):
            counts["theta30"] += 1
            first.setdefault("theta30", {"radical_mask": radical, "first_row": pivot, "beta_hits": found})
    for a in range(16):
        for b in range(a + 1, 16):
            radial_pair = (1 << a) | (1 << b)
            terms: dict[int, int] = {}
            for mask, coefficient in source28.items():
                phase, out = wedge(radial_pair, mask)
                if phase:
                    terms[out] = terms.get(out, 0) + phase * coefficient
            terms = {mask: value for mask, value in terms.items() if value}
            vector, checked, found = project(terms, beta, index)
            checks += checked
            hits += found
            if pivot := first_nonzero(vector):
                counts["theta28"] += 1
                first.setdefault("theta28", {"radical_pair": [a, b], "first_row": pivot, "beta_hits": found, "terms": len(terms)})
    assert checks == 519680 and hits == 454
    assert counts == {"theta30": 146, "theta28": 98}
    assert first["theta30"] == {"radical_mask": 32833, "first_row": [128, -32, 0], "beta_hits": 1}
    assert first["theta28"] == {"radical_pair": [0, 3], "first_row": [80, -32, 0], "beta_hits": 2, "terms": 13}
    assert current["theta30_first_nonzero"] == first["theta30"]
    assert current["theta28_first_nonzero"] == first["theta28"]

    report = {
        "schema": "p06-curvature-fourform-typed-unit-independent-audit-v1",
        "passed": True,
        "typed_BZ_diagonal": -16,
        "beta_norm_numerator": 7168,
        "beta_norm_imaginary": 0,
        "beta_denominator": pre["beta_denominator"],
        "corrected_active_word": "formal mask >> 16; pure radical right-Q exterior words do not add active partners",
        "superseded_active_word": "reverse16(all radical labels) OR (formal mask >> 16), valid for the archived L^3 construction but not for pure radical Q descendants",
        "source30_terms": len(source30),
        "source28_terms": len(source28),
        "nonzero_radical_word_cases": counts,
        "first_nonzero": first,
        "beta_action_hits": hits,
        "word_direct_checks": checks,
        "superseded_receipt": {"path": str(OLD.relative_to(ROOT)), "sha256": sha(OLD), "numeric_witnesses_invalid": True, "positive_verdict_recovered_independently": True},
        "current_receipt": {"path": str(CURRENT.relative_to(ROOT)), "sha256": sha(CURRENT), "all_counts_and_first_pivots_reproduced": True},
        "scope": "At the fixed null frame and typed A330 highest, corrected exact scalar-source projection is nonzero at constant N3 after radical exterior words. The archived beta norm is nonzero, so the coefficient is a unit in the complete full-source scalar Morita lattice. The complete scalar source isotypic lies in both C_sigma branches, but the raw theta28/theta30 source need not; the projected source is frame-local, and no curvature-generator relation, global polynomial map, or physical right-factor line is checked.",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in (GAMMA, BETA, PREFLIGHT, OLD, CURRENT, SOURCE_THEOREM, CYCLIC)},
    }
    RESULT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(RESULT))


if __name__ == "__main__":
    main()
