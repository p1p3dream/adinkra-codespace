#!/usr/bin/env python3
"""Exact character and scalar-line preflight for the next A330 grade."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter
from pathlib import Path

import numpy as np

from p06_psi_q2_hom_inventory import VECTOR, add, decompose, dimension, sym_weights, tensor
from p06_curvature_fourform_grade26_hom_independent import fixture
from p06_curvature_fourform_typed_unit_gate import exterior_wedge, project, first_nonzero
from p06_curvature_fourform_theta28_scalar_gate import BETA, ROOT, sign

OUT = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-preflight.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


fourform = Counter(add(*(VECTOR[i] for i in ids)) for ids in itertools.combinations(range(11), 4))
assert sum(fourform.values()) == 330 and decompose(fourform) == {"00010": 1}
expected = [{"00010": 1}, {"00100": 1}, {"00010": 2, "10002": 1}, {"00100": 1}, {}]
channels = []
for q in range(5):
    theta = 24 + 2 * q
    source = decompose(tensor(sym_weights(q), fourform))
    target = fixture(theta)
    common = {label: source[label] * target[label] for label in source.keys() & target.keys()}
    assert common == expected[q]
    assert sum(dimension(label) * multiplicity for label, multiplicity in source.items()) == sum(sym_weights(q).values()) * 330
    channels.append({"momentum_degree": q, "theta_level": theta, "irreps": common,
                     "hom_dimension": sum(common.values())})

bb = BETA.read_bytes()
assert bb[:8] == b"W22UNIT1" and len(bb) == 2333024
offset = 8 + 312
radicals = np.frombuffer(bb, dtype="<u4", count=560, offset=offset).tolist()
offset += 560 * 4
beta = np.frombuffer(bb, dtype="<i8", count=143360 * 2, offset=offset).reshape(143360, 2)
rid = {mask: index for index, mask in enumerate(radicals)}

source = {(1 << 30) | (1 << 31): -16}
for order in range(1, 4):
    next_source = {}
    for a in range(16):
        pair = (1 << a) | (1 << (31 - a))
        for mask, coefficient in source.items():
            wedge_sign, output = exterior_wedge(pair, mask)
            if wedge_sign:
                next_source[output] = next_source.get(output, 0) + sign(a) * wedge_sign * coefficient
    assert all(value % order == 0 for value in next_source.values())
    source = {mask: value // order for mask, value in next_source.items() if value}
assert len(source) == 364
assert all(mask.bit_count() == 8 and (mask & 65535).bit_count() == 3 for mask in source)
row, checked_words, beta_hits = project(source, beta, rid)
assert first_nonzero(row) == [86, 384, 0]
assert sum(bool(a or b) for a, b in row) == 8

receipt = {
    "schema": "p06-curvature-fourform-grade24-preflight-v1",
    "passed": True,
    "hom_channels": channels,
    "total_hom_dimension": 6,
    "new_channel": "q2 theta28 10002, dimension 4290; absent from grade26 Hom",
    "q0_source": "(L^3/3!) wedge Z4(A), A=v1 wedge v2 wedge v3 wedge v4, correctly raised index",
    "q0_source_terms": len(source),
    "q0_max_abs_coefficient": max(map(abs, source.values())),
    "q0_scalar_beta_first_nonzero": first_nonzero(row),
    "q0_scalar_beta_nonzero_components": sum(bool(a or b) for a, b in row),
    "q0_scalar_beta_word_checks": checked_words,
    "q0_scalar_beta_hits": beta_hits,
    "inference": "The q0 grade24 source has a nonzero fixed-frame scalar unit before source constraints; the new q2 10002 channel makes this a genuinely new correction family.",
    "next_gate": "Construct exact theta28 10002 highest source and the Sym2(p) tensor A Clebsch, then test the full three-column transverse210 M_sigma/N_old residual rank. Only if a nonzero transverse kernel survives, add the q1/q3 and longitudinal120 columns.",
    "stop_condition": "If the transverse210 residual matrix has rank three in each branch, no unrestricted grade24 map can retain that transverse sector. A full no-go also requires ruling out longitudinal-only maps; do not infer it from transverse rank alone.",
    "scope": "Character inventory and one scalar projection only. No raw C_sigma membership, global polynomial source, physical-null84 retention, or chain map is claimed.",
    "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (BETA, ROOT / "src/eleven_dimensional_prepotential.rs")},
}
OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
print(sha(OUT))
