#!/usr/bin/env python3
"""Superseded diagnostic: active Fock word wrongly reflects pure radicals.

Retained to reproduce its historical numerical output only. The typed v2
screen in p06_curvature_fourform_typed_unit_gate.py is the valid result.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/11d-offshell-work/P06"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
BETA = ROOT / "results/constrained_construction_weyl_theta22_overlap_v2/preflight.json.bin"
PREFLIGHT = ROOT / "results/constrained_construction_weyl_theta22_overlap_v2/preflight.json"
FIXTURE = ROOT / "src/eleven_dimensional_prepotential.rs"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sign(a: int) -> int:
    return -1 if (a & 21).bit_count() & 1 else 1


def cp(a: int) -> int:
    return -1 if (a & 5).bit_count() & 1 else 1


def cf(u: int) -> int:
    return -1 if (u & 170).bit_count() & 1 else 1


def reverse16(a: int) -> int:
    return int(f"{a:016b}"[::-1], 2)


def word(mask: int, u: int) -> tuple[int, int]:
    a, b = mask & 255, reverse16(mask) & 255
    ann, cre, both = a & ~b, b & ~a, a & b
    if (u & ann) != ann or (u & cre):
        return 0, u
    inv, scale, jw = 0, 1, both
    for k in range(8):
        if (ann | cre) >> k & 1:
            jw ^= (1 << k) - 1
        if (ann | both) >> k & 1:
            scale *= -cp(k)
        if b >> k & 1:
            inv += (a >> (k + 1)).bit_count() + (b >> (k + 1)).bit_count()
    scale *= 1 << ann.bit_count()
    return scale * (-1 if (inv + (u & jw).bit_count()) & 1 else 1), u ^ (ann | cre)


def act(gen: int, u: int) -> tuple[int, int]:
    a, ann = (gen if gen < 8 else 15 - gen), gen < 8
    if bool(u & (1 << a)) != ann:
        return 0, u
    c = -1 if (u & ((1 << a) - 1)).bit_count() & 1 else 1
    if ann:
        c *= -2 * cp(a)
    return c, u ^ (1 << a)


def direct(mask: int, u: int) -> tuple[int, int]:
    seq = []
    for a in range(8):
        if mask & (1 << a):
            seq.append(a)
        if mask & (1 << (15 - a)):
            seq.append(15 - a)
    inv = sum(x > y for i, x in enumerate(seq) for y in seq[i + 1 :])
    c = -1 if inv & 1 else 1
    v = u
    for a in range(7, -1, -1):
        aa, bb = bool(mask & (1 << a)), bool(mask & (1 << (15 - a)))
        if aa and bb:
            c *= -cp(a) * (-1 if v & (1 << a) else 1)
        elif aa or bb:
            d, v = act(a if aa else 15 - a, v)
            if not d:
                return 0, v
            c *= d
    return c, v


def main() -> None:
    gb = GAMMA.read_bytes()
    assert gb[:8] == b"SQPGATE1"
    gamma = np.frombuffer(gb, dtype="<i2", count=11 * 32 * 32, offset=72).astype(np.int64).reshape(11, 32, 32)
    c = np.zeros((32, 32), dtype=np.int64)
    for a in range(32):
        c[a, 31 - a] = sign(a)
    # The four vectors are mutually orthogonal null vectors, so the ordered
    # Clifford product is already the normalized antisymmetric Gamma_[4].
    bivector = gamma[1] @ gamma[2] @ gamma[3] @ gamma[4] @ (-c)
    assert np.array_equal(bivector, -bivector.T)
    support = [(a, b, int(bivector[a, b])) for a in range(32) for b in range(a + 1, 32) if bivector[a, b]]
    assert support == [(0, 1, -1)]

    pre = json.loads(PREFLIGHT.read_text())
    assert pre["passed"] is False and pre["bad"] == 0 and pre["norm_bad"] == 0
    assert pre["beta_coefficients"] == 143360 and pre["beta_replays"] == 1
    bb = BETA.read_bytes()
    assert bb[:8] == b"W22UNIT1" and len(bb) == 2333024
    # Offset is fixed by the archived binary's complete six-array size.
    offset = 8 + 312
    radical_masks = np.frombuffer(bb, dtype="<u4", count=560, offset=offset).tolist()
    assert radical_masks[0] == 7 and radical_masks[-1] == (7 << 13)
    offset += 560 * 4
    beta = np.frombuffer(bb, dtype="<i8", count=143360 * 2, offset=offset).reshape(143360, 2)
    rindex = {mask: i for i, mask in enumerate(radical_masks)}
    assert len(rindex) == 560

    tested = 0
    beta_support = 0
    term_receipts = []
    full = np.zeros((256, 2), dtype=np.int64)
    theta30_first_radical_hits = 0
    for a in range(2, 16):
        radical = 3 | (1 << a)
        active = 1 << (15 - a)
        formal_mask = radical | (1 << (31 - a))
        t = reverse16(radical) | active
        assert formal_mask.bit_count() == 4 and radical.bit_count() == 3
        rid = rindex[radical]
        coeff = -sign(a)
        hit = 0
        for j in range(256):
            w, row = word(t, j)
            d, dr = direct(t, j)
            assert w == d and (not w or row == dr)
            tested += 1
            if w:
                value = beta[(row ^ 255) * 560 + rid]
                if value[0] or value[1]:
                    hit += 1
                    full[j] += coeff * cp(0) * cp(1) * cp(a) * cf(row) * w * value
        beta_support += sum(bool(beta[i * 560 + rid, 0] or beta[i * 560 + rid, 1]) for i in range(256))
        assert hit == 0
        term_receipts.append({"pair": a, "formal_mask": formal_mask, "radical_mask": radical, "coefficient": coeff, "beta_action_hits": hit})
        # The theta30 four-form copy is the primitive D0 wedge D1 source.
        # Its first radical exterior descendant has no active factor.
        # Test all 14 independent radical directions rather than assuming
        # the theta28 Lefschetz descendant is the only one.
        tr = reverse16(radical)
        for j in range(256):
            w, row = word(tr, j)
            d, dr = direct(tr, j)
            assert w == d and (not w or row == dr)
            if w:
                value = beta[(row ^ 255) * 560 + rid]
                theta30_first_radical_hits += int(bool(value[0] or value[1]))
    assert tested == 14 * 256 and not np.any(full)
    assert theta30_first_radical_hits == 0

    fixtures = FIXTURE.read_text().split('const LOWER_LEVEL_FIXTURES: [&str; 17] = [', 1)[1].split('];', 1)[0].splitlines()
    assert '00010' in fixtures[5] and '00010' in fixtures[7]
    report = {
        "schema": "p06-curvature-fourform-theta28-scalar-gate-v1",
        "passed": True,
        "candidate": "Formal Gamma_[v1 v2 v3 v4] C^-1 bivector, then L wedge, theta28, q=0; physical A_I variance not yet bound",
        "bivector_support": support,
        "formal_terms": term_receipts,
        "radical_degree": 3,
        "word_direct_checks": tested,
        "scalar_beta_source_entries_nonzero": beta_support,
        "individual_beta_action_hits": 0,
        "theta30_first_radical_beta_action_hits": theta30_first_radical_hits,
        "complete_scalar_projection_nonzero": 0,
        "scope": "Formal D0D1 gamma-four symbol and its L wedge have zero complete scalar Morita projection; each of 14 first radical exterior descendants also vanishes. The physical four-form parameter A_I may require metric-raised gamma arguments w1..w4, which give the opposite active2 symbol. Therefore this is a diagnostic, not a physical84 exclusion. The archived beta operator passed its own checks although the historical Weyl source failed its distinct physical-line test.",
        "inputs_sha256": {str(p.relative_to(ROOT)): sha(p) for p in (GAMMA, BETA, PREFLIGHT, FIXTURE)},
    }
    path = OUT / "actual-image-curvature-fourform-theta28-scalar-negative.json"
    path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(path))


if __name__ == "__main__":
    main()
