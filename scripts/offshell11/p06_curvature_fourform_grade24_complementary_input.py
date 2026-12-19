#!/usr/bin/env python3
"""Compare an old physical four-form parameter with the gauge parameter."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_curvature_fourform_grade24_null84_scalar_gate import (
    ROOT, OUT, BETA, JOIN, SCALAR, FULL, GAMMA, beta, rid, J,
    z_b, z_v, z_w, lefschetz, project, first_nonzero, physical,
)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


# At p=v1, A'=w1 wedge B has i_p A'=B/2. The q0, q1, q2b source
# pieces have radical degrees 5, 3, and 1 respectively. The q1 piece
# is -10*(1/2)*(L²/2!)Z3(B) = -5*(L²/2!)Z3(B).
q1 = lefschetz(lefschetz(z_b, 1), 2)
q1 = {mask: -5 * value for mask, value in q1.items()}
assert len(q1) == 182 and all((mask & 65535).bit_count() == 3 for mask in q1)
q0 = lefschetz(lefschetz(lefschetz(z_w, 1), 2), 3)
q2 = lefschetz(z_v, 1)
assert all((mask & 65535).bit_count() == 5 for mask in q0)
assert all((mask & 65535).bit_count() == 1 for mask in q2)

row, checks, hits = project(q1, beta, rid)
assert first_nonzero(row) == [86, -960, 0]
assert sum(bool(a or b) for a, b in row) == 8
right = physical(J, row)
support = [(i, a, b) for i, (a, b) in enumerate(right) if a or b]
assert support == [(48, 0, 15360), (95, 0, 15360), (118, 0, 15360)]

receipt = {
    "schema": "p06-curvature-fourform-grade24-complementary-old-input-v1",
    "passed": True,
    "null_momentum": "p=v1, g(v1,w1)=1/2",
    "old_physical_parameter": "A'=w1 wedge B, B=v2 wedge v3 wedge v4; i_p A'=B/2 and P_G(A')=p wedge B/2 nonzero",
    "old_gauge_parameter": "A=p wedge B, P_G(A)=0, from the separate gauge-obstruction receipt",
    "new_source_radical_degrees": {"q0": 5, "q1": 3, "q2b": 1},
    "leading_scalar_source": "-5 (L²/2!) Z3(B), the q1 piece at s=0",
    "beta_first_nonzero": first_nonzero(row),
    "beta_nonzero_components": 8,
    "beta_word_checks": checks,
    "beta_hits": hits,
    "physical_right_factor_support": support,
    "inference": "The old physical input also has a nonzero intrinsic scalar/84 overlap, but this does not repair the same map's nonzero image on the old gauge relation. The map still cannot descend to Pbar.",
    "scope": "One complementary null input and its scalar Morita component only. No full selector membership or full-image 9-jet is claimed.",
    "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (BETA, JOIN, SCALAR, FULL, GAMMA)},
}
path = OUT / "actual-image-curvature-fourform-grade24-complementary-old-input.json"
path.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
print(sha(path))
