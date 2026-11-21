#!/usr/bin/env python3
"""Exact longitudinal Fhat rank on certified h8 and h10-isolated source spans."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_full38_post_h4_intersection import nullspace, rank, rref


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
NAMES = [
    "actual-image-curvature-fourform-grade10-full38-stream-rank.json",
    "actual-image-curvature-fourform-grade10-full38-stream-independent-audit-v2.json",
    "actual-image-curvature-fourform-grade10-h8-five-row-necessary-binder-v1.json",
    "actual-image-curvature-fourform-grade10-h8-five-row-independent-binder-v1.json",
    "actual-image-curvature-fourform-grade10-h10-inherited-two-row-preflight-v1.json",
    "actual-image-curvature-fourform-grade10-h10-all-block-inventory-v1.json",
    "actual-image-curvature-fourform-grade10-h8-h10-joint-independent-audit-v1.json",
]
OUT = BASE / "actual-image-curvature-fourform-grade10-post-h8-h10-nonnull-image-rank-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def det3(matrix):
    a,b,c = matrix[0]
    d,e,f = matrix[1]
    g,h,i = matrix[2]
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)


def image_response(witness, basis):
    return [[sum(row[i]*v[i] for i in range(38)) for v in basis] for row in witness]


def main():
    assert not OUT.exists()
    paths = [BASE / name for name in NAMES]
    full,full_ind,h8,h8_ind,h10,inventory,joint_ind = [json.loads(path.read_text()) for path in paths]
    assert all(x["passed"] for x in (full,full_ind,h8,h8_ind,h10,inventory,joint_ind))
    source_h6 = inventory["indices_by_first_height"]["6"]
    inherited = [8,9,24,33,36]
    rows = [[Fraction(x) for x in row] for row in h10["two_by_five_inherited_raw_target_matrix"]]
    branches = {}
    for sign in ("plus","minus"):
        witness_records = full["branches"][sign]["image_witnesses"]
        witness = [[Fraction(x) for x in item["row"]] for item in witness_records]
        assert len(witness) == 3 and full["branches"][sign]["constrained_longitudinal120_image_rank"] == 3
        B = [[Fraction(x) for x in v] for v in h8["branches"][sign]["remaining_source_basis"]]
        assert len(B) == 17
        image17 = image_response(witness,B)
        assert rank(image17,17) == 3
        constrained = [[v[i] for v in B] for i in [*source_h6,0]]
        assert rank(constrained,17) == 5
        coefficients = nullspace(constrained,17)
        I = [[sum(c[j]*B[j][i] for j in range(17)) for i in range(38)] for c in coefficients]
        assert len(I) == 12
        selected = [[sum(row[k]*v[inherited[k]] for k in range(5)) for v in I] for row in rows]
        assert rank(selected,12) == 2
        survivors = nullspace(selected,12)
        J = [[sum(c[j]*I[j][i] for j in range(12)) for i in range(38)] for c in survivors]
        assert len(J) == 10 and rank(J,38) == 10
        image10 = image_response(witness,J)
        assert rank(image10,10) == 3
        pivots = rref(image10,10)[1]
        assert len(pivots) == 3
        minor = det3([[row[i] for i in pivots] for row in image10])
        assert minor
        branches[sign] = {
            "certified_post_h8_source_dimension":17,
            "normalized_nonnull_Fhat_rank_on_post_h8_17_plane":3,
            "h10_source_guided_isolating_dimension":12,
            "h10_two_row_kernel_inside_isolating_subspace_dimension":10,
            "normalized_nonnull_Fhat_rank_on_that_10_plane":3,
            "image_witness_cells":[item["cell"] for item in witness_records],
            "image_minor_basis_indices":pivots,
            "exact_image_minor":str(minor),
        }
    receipt = {
        "schema":"p06-grade10-post-h8-h10-nonnull-image-rank-v1",
        "passed":True,
        "scope":"Exact normalized nonnull p=z longitudinal120 Fhat source-image rank only, using the independently certified all-row full38 rank3 upper bound and three exact witness rows. The h8 five-row residual17 and a 10D subspace satisfying both selected h10 equations each retain full image rank3 in both branches. This does not prove any null selector, integral image, mixed-grade or off-shell result.",
        "branches":branches,
        "input_sha256":{str(path.relative_to(ROOT)):sha(path) for path in paths},
    }
    OUT.write_text(json.dumps(receipt,sort_keys=True,separators=(",",":"))+"\n")
    print(OUT,sha(OUT))


if __name__=="__main__":main()
