#!/usr/bin/env python3
"""Typed gamma-four duality and exact null scalar-row unit screens."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

from p06_curvature_fourform_theta28_scalar_gate import GAMMA, BETA, PREFLIGHT, FIXTURE, ROOT, OUT, sha, sign, cp, cf, reverse16, word, direct


def exterior_wedge(left: int, right: int) -> tuple[int, int]:
    if left & right:
        return 0, 0
    inversions = sum((right & ((1 << a) - 1)).bit_count() for a in range(32) if left & (1 << a))
    return (-1 if inversions & 1 else 1), left | right


def project(terms: dict[int, int], beta: np.ndarray, rid: dict[int, int]) -> tuple[list[list[int]], int, int]:
    output = [[0, 0] for _ in range(256)]
    checks = 0
    contributions = 0
    for mask, coeff in terms.items():
        assert mask.bit_count() >= 3
        radical = mask & 65535
        assert radical.bit_count() == 3
        active = mask >> 16
        # The beta index records radical factors separately. The active
        # Fock word contains only actual active factors. Inserting reflected
        # radical labels here would invent their missing L partners.
        t = active
        s = rid[radical]
        c = 1
        for a in range(16):
            if radical & (1 << a):
                c *= cp(a)
        for j in range(256):
            w, row = word(t, j)
            d, dr = direct(t, j)
            assert w == d and (not w or row == dr)
            checks += 1
            if not w:
                continue
            value = beta[(row ^ 255) * 560 + s]
            factor = coeff * c * cf(row) * w
            if value[0] or value[1]:
                contributions += 1
            output[j][0] += factor * int(value[0])
            output[j][1] += factor * int(value[1])
    return output, checks, contributions


def first_nonzero(row: list[list[int]]) -> list[int] | None:
    for i, (a, b) in enumerate(row):
        if a or b:
            return [i, a, b]
    return None


def main() -> None:
    gb = GAMMA.read_bytes()
    assert gb[:8] == b"SQPGATE1"
    gamma = np.frombuffer(gb, dtype="<i2", count=11 * 32 * 32, offset=72).astype(np.int64).reshape(11, 32, 32)
    c = np.zeros((32, 32), dtype=np.int64)
    for a in range(32):
        c[a, 31 - a] = sign(a)

    def product(indices: tuple[int, ...]) -> np.ndarray:
        value = np.eye(32, dtype=np.int64)
        for index in indices:
            value = value @ gamma[index]
        return value

    lower = c @ product((1, 2, 3, 4))
    # g(v_i,w_j)=delta_ij/2, so Gamma_upper(v_i)=2 Gamma_lower(w_i).
    upper = 16 * product((6, 7, 8, 9)) @ (-c)
    assert np.array_equal(lower, -lower.T) and np.array_equal(upper, -upper.T)
    lower_support = [[a, b, int(lower[a, b])] for a in range(32) for b in range(a + 1, 32) if lower[a, b]]
    upper_support = [[a, b, int(upper[a, b])] for a in range(32) for b in range(a + 1, 32) if upper[a, b]]
    assert lower_support == [[30, 31, 1]] and upper_support == [[30, 31, -16]]
    pairing = sum(int(lower[a, b]) * int(upper[a, b]) for a in range(32) for b in range(a + 1, 32))
    assert pairing == -16
    assert pairing - int(lower[30, 31] * upper[30, 31]) == 0

    pre = json.loads(PREFLIGHT.read_text())
    assert pre["passed"] is False and all(pre[k] == 0 for k in ("bad", "word_bad", "norm_bad", "parity_bad"))
    assert pre["beta_coefficients"] == 143360 and pre["beta_replays"] == 1
    bb = BETA.read_bytes()
    assert bb[:8] == b"W22UNIT1" and len(bb) == 2333024
    offset = 8 + 312
    radical_masks = np.frombuffer(bb, dtype="<u4", count=560, offset=offset).tolist()
    offset += 560 * 4
    beta = np.frombuffer(bb, dtype="<i8", count=143360 * 2, offset=offset).reshape(143360, 2)
    rid = {mask: i for i, mask in enumerate(radical_masks)}
    assert len(rid) == 560

    source30 = {(1 << 30) | (1 << 31): -16}
    source28: dict[int, int] = {}
    for a in range(16):
        pair = (1 << a) | (1 << (31 - a))
        for mask, coeff in source30.items():
            w, out = exterior_wedge(pair, mask)
            if w:
                source28[out] = source28.get(out, 0) + sign(a) * w * coeff
    source28 = {mask: value for mask, value in source28.items() if value}
    assert len(source28) == 14 and all((mask & 65535).bit_count() == 1 for mask in source28)

    theta30 = []
    theta28 = []
    total_checks = 0
    for r in radical_masks:
        w, mask = exterior_wedge(r, next(iter(source30)))
        assert w == 1
        projected, checks, hits = project({mask: -16}, beta, rid)
        total_checks += checks
        if first := first_nonzero(projected):
            theta30.append({"radical_mask": r, "first_row": first, "beta_hits": hits})
    for a in range(16):
        for b in range(a + 1, 16):
            pair = (1 << a) | (1 << b)
            terms: dict[int, int] = {}
            for mask, coeff in source28.items():
                w, out = exterior_wedge(pair, mask)
                if w:
                    terms[out] = terms.get(out, 0) + w * coeff
            terms = {mask: value for mask, value in terms.items() if value}
            projected, checks, hits = project(terms, beta, rid)
            total_checks += checks
            if first := first_nonzero(projected):
                theta28.append({"radical_pair": [a, b], "first_row": first, "beta_hits": hits, "terms": len(terms)})
    assert theta30 and theta28
    assert total_checks == (560 + 1470) * 256

    report = {
        "schema": "p06-curvature-fourform-typed-scalar-unit-gate-v2",
        "passed": True,
        "physical_parameter": "upper A=v1 wedge v2 wedge v3 wedge v4; lower input components paired with Gamma_upperI",
        "metric": "g(v_i,w_j)=delta_ij/2; Gamma_upper(v_i)=2 Gamma_lower(w_i)",
        "lower_B_support": lower_support,
        "upper_Z_support": upper_support,
        "BZ_diagonal": pairing,
        "BZ_mutation_zeroed_pivot": 0,
        "source_theta30": "-16 D30 wedge D31, radical N0",
        "source_theta28_terms": len(source28),
        "source_theta28_radical_degree": 1,
        "theta30_three_radical_nonzero_cases": len(theta30),
        "theta30_first_nonzero": theta30[0],
        "theta28_two_radical_nonzero_cases": len(theta28),
        "theta28_first_nonzero": theta28[0],
        "word_direct_checks": total_checks,
        "scope": "Typed BZ duality and complete scalar beta row give nonzero N3 scalar coefficients after formal radical exterior words from the physical A330 highest source. The beta index handles radical factors; Fock words contain actual active factors only. This is a unit in the full intrinsic scalar image lattice, conditional on the standard radical-word interpretation; raw source membership in C_sigma, curvature-generator relations, and a physical module map remain untested. Both prior formal Gamma-v zero and first typed v1 projection receipts are superseded.",
        "inputs_sha256": {str(p.relative_to(ROOT)): sha(p) for p in (GAMMA, BETA, PREFLIGHT, FIXTURE)},
    }
    path = OUT / "actual-image-curvature-fourform-typed-scalar-unit-v2.json"
    path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(path))


if __name__ == "__main__":
    main()
