#!/usr/bin/env python3
"""Exact full-weight transverse210 join for the grade26 four-form family."""
from __future__ import annotations

import hashlib
import json
import struct
from collections import Counter
from pathlib import Path

from p06_curvature_fourform_raw_membership_seal import ROOT, BASE, RUN, source30, to_theta, payload, sha
from p06_curvature_fourform_typed_unit_gate import exterior_wedge
from p06_curvature_fourform_theta28_scalar_gate import sign

PBW = ROOT / "results/primitive_scalar_pbw_v2/device.json.bin"
SOURCE26 = BASE / "actual-image-curvature-fourform-typed-gamma26-payload.bin"
MUTANT = BASE / "actual-image-curvature-fourform-typed-gamma26-mutant.bin"

source26: dict[int, int] = {}
for a in range(16):
    for b in range(a + 1, 16):
        pair_a = (1 << a) | (1 << (31 - a))
        pair_b = (1 << b) | (1 << (31 - b))
        w1, pair = exterior_wedge(pair_a, pair_b)
        if not w1:
            continue
        for mask, coeff in source30.items():
            w2, out = exterior_wedge(pair, mask)
            if w2:
                source26[out] = source26.get(out, 0) + sign(a) * sign(b) * w1 * w2 * coeff
source26 = {mask: coeff for mask, coeff in source26.items() if coeff}
assert len(source26) == 91 and payload(SOURCE26) == to_theta(source26)
mut = payload(MUTANT)
base = payload(SOURCE26)
changed = [m for m in base if mut[m] != base[m]]
assert len(changed) == 1 and mut[changed[0]] == base[changed[0]] + 1


def read_sparse(name: str) -> tuple[int, int, list[dict[int, int]]]:
    b = (RUN / name).read_bytes()
    assert b[:8] == b"P06GAV1\0"
    cells, grade = struct.unpack_from("<II", b, 8)
    offset = 16
    channels = []
    for _ in range(4):
        n = struct.unpack_from("<I", b, offset)[0]
        offset += 4
        values = {}
        for _ in range(n):
            cell, value = struct.unpack_from("<Iq", b, offset)
            offset += 12
            assert value and cell not in values
            values[cell] = value
        channels.append(values)
    assert offset == len(b)
    return cells, grade, channels


cells2, grade2, q2 = read_sparse("normal.bin")
cells6, grade6, q0 = read_sparse("theta26.bin")
assert cells2 == cells6 == 1312584 and grade2 == 2 and grade6 == 6
for channel in (1, 2, 3):
    assert q0[channel] == {cell: 11 * value for cell, value in q2[channel].items()}
image = {cell: q0[0].get(cell, 0) - 11 * q2[0].get(cell, 0) for cell in q0[0].keys() | q2[0].keys()}
image = {cell: value for cell, value in image.items() if value}
assert len(image) == 80 and image[min(image)] == -570240 and min(image) == 90876

pbw = PBW.read_bytes()
assert pbw[:8] == b"OMEGAPB1"
states = struct.unpack_from("<65536I", pbw, 64)


def weights(state: int) -> tuple[int, ...]:
    return tuple(sum(1 if ((a >> (4 - axis)) & 1) == 0 else -1
                     for a in range(16) if state & (1 << a)) for axis in range(5))


counts = Counter((state.bit_count(), weights(state)) for state in states)
degree_cells = {}
target_weight = (2, 2, 2, 2, 0)
for shift in range(-6, 7, 2):
    degree_cells[shift] = sum(n * counts.get((degree + shift, tuple(x + y for x, y in zip(weight, target_weight))), 0)
                              for (degree, weight), n in counts.items())
assert degree_cells == {-6: 0, -4: 0, -2: 0, 0: 0, 2: 1312584, 4: 0, 6: 0}

normal = (RUN / "theta26.json").read_bytes()
for mode in ("replay", "memcheck", "synccheck"):
    assert (RUN / f"gamma26-{mode}.json").read_bytes() == normal
    if mode != "replay":
        assert "ERROR SUMMARY: 0 errors" in (RUN / f"gamma26-{mode}.log").read_text()
report26 = json.loads(normal)
assert report26["membership_nonzero"] == [0, 0, 24128]
assert report26["membership_first_value"] == [0, 0, -366080]
mutation = json.loads((RUN / "gamma26-mutation.json").read_text())
assert mutation["membership_first_value"] == [0, 0, -368160]

inputs = [PBW, SOURCE26, MUTANT, RUN / "normal.bin", RUN / "theta26.bin",
          RUN / "normal.json", RUN / "theta26.json", RUN / "gamma26-mutation.json",
          ROOT / "cuda/p06_curvature_fourform_raw_membership_v1.cu"]
inputs += [RUN / f"gamma26-{mode}.json" for mode in ("replay", "memcheck", "synccheck")]
inputs += [RUN / f"gamma26-{mode}.log" for mode in ("memcheck", "synccheck")]
receipt = {
    "schema": "p06-curvature-fourform-grade26-transverse-join-v1",
    "passed": True,
    "source_family": "grade26: q0 theta26 (L^2/2) wedge Z(A), q2 theta30 p^2 Z(A); at p=z, p^2=1",
    "test_input": "p=z, A=v1 wedge v2 wedge v3 wedge v4, transverse irreducible Spin10 210",
    "source26_terms": len(source26),
    "target_weight": list(target_weight),
    "all_even_degree_shift_cells": {str(k): v for k, v in degree_cells.items()},
    "complete_weight_cells": 1312584,
    "N_old_exact_relation": "N_old(q0)=11 N_old(q2) on all 24128 nonzero sparse cells and all zero cells",
    "M_plus_minus_zero": True,
    "constrained_transverse_combination": "q0 - 11 q2",
    "Fhat_nonzero_cells": len(image),
    "Fhat_first_nonzero": [min(image), image[min(image)]],
    "four_mode_byte_identical": True,
    "sanitizer_errors": 0,
    "mutation": {"theta_mask": changed[0], "coefficient_before": base[changed[0]], "coefficient_after": mut[changed[0]],
                 "N_old_first_value_before": -366080, "N_old_first_value_after": -368160},
    "scope": "Exact generic-nonnull transverse Spin10 210 constrained source and nonzero Fhat image for the grade26 two-channel combination. Complete weight coverage follows from all Fock degree shifts. Longitudinal Spin10 120, full A330 gauge/relations, generic-null physical84, and a global curvature-module map remain open.",
    "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in inputs},
}
target = BASE / "actual-image-curvature-fourform-grade26-transverse-join.json"
target.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
print(sha(target))
