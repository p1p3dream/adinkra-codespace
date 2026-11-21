#!/usr/bin/env python3
"""Exact first-height grade-14 q5 hook obstruction on the common four-form input."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
from p06_grade16_q4_h1_selector_gate import target_row
from p06_grade20_q3_h3_selector_span import exterior_transform

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
JETS = P06 / "actual-image-curvature-fourform-grade14-first-hook-common-jets.json"
FULL = P06 / "actual-image-curvature-fourform-grade14-full20-rank.json"
PAIR = P06 / "actual-image-curvature-fourform-grade14-high-hook-field-pairing-independent-audit.json"
HIGHEST = P06 / "actual-image-curvature-fourform-grade22-h2-type768-highest-independent-audit.json"
OUT = P06 / "actual-image-curvature-fourform-grade14-q5-h0-selector-gate.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path: Path) -> dict[int, int]:
    data = path.read_bytes()
    assert data[:8] == b"P06H14J1"
    count = struct.unpack_from("<I", data, 8)[0]
    assert len(data) == 12 + 12 * count
    return dict(struct.unpack_from("<Iq", data, 12 + 12 * i) for i in range(count))


def main() -> None:
    jets = json.loads(JETS.read_text())
    full = json.loads(FULL.read_text())
    assert jets["passed"] and full["passed"] and full["complete_grade14"]
    assert json.loads(PAIR.read_text())["passed"]
    assert json.loads(HIGHEST.read_text())["passed"]
    entries = jets["entries"]
    q5 = next(x for x in entries if x["name"] == "q5-theta24-30010")
    block = next(x for x in q5["blocks"] if x["height"] == 0)
    assert block["N"] == 0 and block["s_order"] == 0 and block["terms"] == 70
    source = ROOT / block["payload"]
    assert sha(source) == block["payload_sha256"]
    split = load(source)
    raw = fock.GAMMA.read_bytes()
    assert raw[:8] == b"SQPGATE1"
    gamma = np.frombuffer(raw, dtype="<i2", count=11*32*32, offset=72).astype(np.int64).reshape(11,32,32)
    forward = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    unit = exterior_transform(split, forward, q5["rotor_integer_scale"])
    assert len(unit) == 17920
    prepared = fock.terms(sorted(unit.items()))
    pbw = fock.load_pbw()
    inverse = {state:i for i,state in enumerate(pbw[0])}
    inp, out = 32389, 28566
    value, after_n, image_n = target_row(prepared, unit, inp, out, pbw, inverse)
    assert (value, after_n, image_n) == (3168000, 80, 4)
    other = {}
    for output in (40809, 26886, 38409):
        other[output] = target_row(prepared, unit, inp, output, pbw, inverse)[0]
    assert other == {40809:-3168000, 26886:12672000, 38409:-12672000}
    mask = 1591738368
    assert split[mask] == 300
    one = exterior_transform({mask:1}, forward, q5["rotor_integer_scale"])
    mutation = target_row(fock.terms(sorted(one.items())), one, inp, out, pbw, inverse)[0]
    assert mutation == 10560
    # At grade 14, theta=14+2q; h=2N+q-1-(32-theta)/2, with nonnegative
    # integral s order. The resulting absolute lower bounds need not be sharp.
    lower = {1:8,2:6,3:4,4:2,5:0,6:2,7:4,8:6}
    names = full["ordered_columns"]
    assert len(names) == 20 and names[-1] == q5["name"]
    assert sum(name.startswith("q5-theta24") for name in names) == 3
    for name in names[:-1]:
        q = int(name[1])
        bound = lower[q]
        if q == 5:
            # The other two q5 channels are s-dressed, not primitive h0.
            assert name in ("q5-theta24-00100", "q5-theta24-20100-s1")
            bound += 2
        assert bound >= 2
    q5_coefficients = {}
    for branch in ("plus", "minus"):
        kernel = full["branches"][branch]["C_integer_kernel_basis"]
        assert len(kernel) == 17 and kernel[-1][-1] == 360
        q5_coefficients[branch] = [v[-1] for v in kernel]
    receipt = {
        "schema": "p06-grade14-q5-h0-selector-gate-v1",
        "passed": True,
        "common_parameter": "A'=w1 wedge (v2 wedge v3 wedge v4), i_p A'=B/2",
        "operator_order": "right radical r on input, then T, then left Fhat; no correction has negative selector height",
        "q5_h0_split_terms": len(split),
        "q5_h0_unit_terms": len(unit),
        "row": {"input": inp, "output": out, "value": value, "after_T_support":after_n, "Fhat_output_support":image_n},
        "other_output_cells": other,
        "split_source_mutation": {"mask":mask,"old_coefficient":300,"delta_if_plus_one":mutation},
        "source_height_lower_bounds_by_q": lower,
        "unique_h0_source_column":q5["name"],
        "q5_source_coefficient_in_both_constrained_kernels":q5_coefficients,
        "input_sha256": {str(p.relative_to(ROOT)):sha(p) for p in (JETS,FULL,PAIR,HIGHEST,fock.GAMMA,fock.PBW,source)},
        "scope": "Necessary first-selector obstruction: q5 theta24 30010 coefficient must vanish in every homogeneous grade14 strict regular-G4 constrained source whose physical null image satisfies the selector. This reduces the 17-dimensional nonnull constrained-source space by one. No claim about the other 16 directions, cross grades, image-only descent, or off-shell presentation."
    }
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(sha(OUT), value, other)


if __name__ == "__main__":
    main()
