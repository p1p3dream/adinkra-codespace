#!/usr/bin/env python3
"""Exact first radical scalar screen for the new theta26 A330 channel."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

from p06_curvature_fourform_typed_unit_gate import exterior_wedge, project, first_nonzero
from p06_curvature_fourform_theta28_scalar_gate import BETA, PREFLIGHT, FIXTURE, ROOT, OUT, sign, sha

bb = BETA.read_bytes()
assert bb[:8] == b"W22UNIT1" and len(bb) == 2333024
offset = 8 + 312
radicals = np.frombuffer(bb, dtype="<u4", count=560, offset=offset).tolist()
offset += 560 * 4
beta = np.frombuffer(bb, dtype="<i8", count=143360 * 2, offset=offset).reshape(143360, 2)
rid = {mask: i for i, mask in enumerate(radicals)}

source30 = {(1 << 30) | (1 << 31): -16}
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
assert len(source26) == 91
assert all(mask.bit_count() == 6 and (mask & 65535).bit_count() == 2 for mask in source26)

results = []
checks = 0
for a in range(16):
    radical = 1 << a
    terms: dict[int, int] = {}
    for mask, coeff in source26.items():
        w, out = exterior_wedge(radical, mask)
        if w:
            terms[out] = terms.get(out, 0) + w * coeff
    terms = {mask: coeff for mask, coeff in terms.items() if coeff}
    row, count, hits = project(terms, beta, rid)
    checks += count
    results.append({"radical": a, "terms": len(terms), "beta_hits": hits, "first_row": first_nonzero(row)})
assert sum(x['terms'] for x in results) == 14 * 91

report = {
    'schema': 'p06-curvature-fourform-grade26-scalar-gate-v1',
    'passed': True,
    'candidate': 'Typed theta26 q0 A330 source (L^2/2) wedge Z(A) on upper A=v1 wedge v2 wedge v3 wedge v4',
    'source_terms': len(source26),
    'initial_radical_degree': 2,
    'first_radical_rows': results,
    'nonzero_radical_directions': [x['radical'] for x in results if x['first_row'] is not None],
    'word_direct_checks': checks,
    'scope': 'One new homogeneous grade26 q0 source channel and its first pure radical exterior descendants. A nonzero N3 scalar beta coefficient is a unit in the full intrinsic scalar image lattice; raw C_sigma membership and the full grade26 correction Hom solve are not tested. No q>0 boost stopping rule is inferred.',
    'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in (BETA, PREFLIGHT, FIXTURE)},
}
target = OUT / 'actual-image-curvature-fourform-grade26-scalar.json'
target.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
print(sha(target))
