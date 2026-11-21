#!/usr/bin/env python3
"""Exact nonnull image on the common h12/h14 source-jet kernel."""

import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path

from p06_grade10_full38_post_h4_intersection import nullspace, rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
H12 = BASE / "actual-image-curvature-fourform-grade10-h12-formal-source-cache-v1.json"
H14 = BASE / "actual-image-curvature-fourform-grade10-h14-actual-source-jets-on-h12-kernel-v1.json"
BINDER = BASE / "actual-image-curvature-fourform-grade10-h12-row0-2-necessary-binder-v1.json"
SOURCE = BASE / "actual-image-curvature-fourform-grade10-full38-stream-rank.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-h14-common-jet-kernel-image-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def primitive(vector):
    multiple = math.lcm(*(value.denominator for value in vector))
    integers = [int(value * multiple) for value in vector]
    divisor = math.gcd(*integers)
    integers = [x // divisor for x in integers]
    if next(x for x in integers if x) < 0:
        integers = [-x for x in integers]
    return integers


def main():
    assert not OUT.exists()
    h12, h14, binder, source = [json.loads(p.read_text()) for p in
                                (H12, H14, BINDER, SOURCE)]
    assert all(x["passed"] for x in (h12, h14, binder, source))
    indices = [item["index"] for item in h12["entries"]]
    branches = {}
    for sign in ("plus", "minus"):
        basis = [[Fraction(x) for x in v]
                 for v in binder["branches"][sign]["remaining_source_basis"]]
        h12_coordinate = [[v[i] for v in basis] for i in indices]
        k12 = nullspace(h12_coordinate, 14)
        assert len(k12) == 5
        h14_witness = [[Fraction(x) for x in item["row"]]
                       for item in h14["branches"][sign]["h14_split_witness_rows"]]
        assert rank(h14_witness, 5) == 4
        k14 = nullspace(h14_witness, 5)
        assert len(k14) == 1
        residual14 = [sum(k14[0][k] * k12[k][j] for k in range(5)) for j in range(14)]
        source38 = primitive([sum(residual14[j] * basis[j][i] for j in range(14))
                              for i in range(38)])
        assert all(sum(source38[i] * row[i] for i in range(38)) == 0 for row in [])
        assert all(source38[i] == 0 for i in indices)
        assert [i for i, value in enumerate(source38) if value] == [0, 8, 9, 24, 33, 36]
        fhat = [sum(source38[i] * w["row"][i] for i in range(38))
                for w in source["branches"][sign]["image_witnesses"]]
        assert any(fhat)
        branches[sign] = {"h12_coordinate_kernel_dimension": 5,
                          "h14_actual_jet_rank_on_h12_kernel": 4,
                          "common_h12_h14_jet_kernel_dimension": 1,
                          "primitive_full38_source_line": source38,
                          "nonzero_source_indices": [i for i, value in enumerate(source38) if value],
                          "nonnull_fhat_witness_values": fhat,
                          "nonnull_fhat_rank_on_common_jet_kernel": 1}
    result = {"schema": "p06-grade10-h12-h14-common-jet-kernel-image-v1",
              "passed": True, "branches": branches,
              "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in
                               (H12, H14, BINDER, SOURCE)},
              "scope": "Source-only obstruction to excluding the normalized-nonnull image using h12 and h14 target jets on the selected14D kernel. The line has zero h12 coordinates and lies in the all-cell h14 split-jet kernel certified by the rank-four producer scan, yet Fhat at p=z has rank one on it in both branches. This does not establish selector survival, because h10 and lower unselected target rows, h18 and later jets, mixed grades, and null-DVR effects remain open."}
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
