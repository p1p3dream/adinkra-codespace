#!/usr/bin/env python3
"""Independent exact h12/Fhat source-rowspace intersection audit."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_selected11_height_quotient_independent_v1 import rank, nullspace


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRODUCER = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-image-factor-linear-algebra-v1.json"
H12 = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-input0-module-rank-v1.json"
H12_AUDIT = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-input0-global-rank-independent-v1.json"
BASIS = BASE / "actual-image-curvature-fourform-grade10-h14-two-row-necessary-binder-v1.json"
IMAGE = BASE / "actual-image-curvature-fourform-grade10-selected11-image-quotient-preflight-v1.json"
N1 = [BASE / f"actual-image-curvature-fourform-grade10-h12-image-factor-n1-{sign}-independent-v1.json"
      for sign in ("plus", "minus")]
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-image-factor-linear-algebra-independent-v1.json"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    assert not OUT.exists()
    paths = [PRODUCER, H12, H12_AUDIT, BASIS, IMAGE, *N1]
    data = {path: json.loads(path.read_text()) for path in paths}
    assert all(item["passed"] for item in data.values())
    for name, digest in data[PRODUCER]["input_sha256"].items():
        assert sha(ROOT / name) == digest
    indices = data[H12]["source_pivot_indices"]
    assert indices == [1, 2, 3, 10, 11, 12, 15, 17, 26]
    branches = {}
    for sign, n1_path in zip(("plus", "minus"), N1):
        basis = [[Fraction(x) for x in col] for col in
                 data[BASIS]["branches"][sign]["remaining_full38_source_basis"]]
        raw = [[sum(Fraction(value) * col[index]
                    for value, index in zip(row, indices)) for col in basis]
               for row in data[H12]["pivot_channel_rows"]]
        witness = [[Fraction(x) for x in row] for row in
                   data[IMAGE]["branches"][sign]["image_witness_rows_on_selected11"]]
        assert rank(raw, 11) == 9 and rank(witness, 11) == 3
        assert rank(raw + witness, 11) == 11
        assert 9 + 3 - 11 == data[PRODUCER]["branches"][sign]["rowspace_intersection_dimension"] == 1
        weights = data[n1_path]["primitive_weights_reconstructed"]
        assert weights == data[PRODUCER]["branches"][sign]["primitive_integer_output_weights"]
        selected = [sum(weight * raw[i][j] for i, weight in enumerate(weights))
                    for j in range(11)]
        assert any(selected)
        assert [str(x) for x in selected] == data[PRODUCER]["branches"][sign]["selected_source_row"]
        assert rank([selected] + witness, 11) == 3
        kernel = nullspace([selected], 11)
        assert len(kernel) == 10
        image_rank = rank([[sum(a*b for a,b in zip(row, vec)) for vec in kernel]
                           for row in witness], 10)
        assert image_rank == 2
        branches[sign] = {
            "h12_raw_pivot_rank": 9,
            "fhat_witness_rank": 3,
            "sum_rowspace_rank": 11,
            "intersection_dimension": 1,
            "primitive_integer_nine_output_weights": weights,
            "selected_row_rank": 1,
            "selected_row_kernel_dimension": 10,
            "fhat_rank_on_selected_row_kernel": 2,
        }
    report = {
        "schema": "p06-grade10-h12-image-factor-linear-algebra-independent-v1",
        "passed": True,
        "branches": branches,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
        "scope": "Exact source linear algebra only. The unique h12/Fhat rowspace intersection gives a primitive nine-output target functional and conditional 11 to10 source reduction with Fhat rank3 to2, provided every h11 ambient correction sector for that functional vanishes. No selector compatibility claim."
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
