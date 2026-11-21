#!/usr/bin/env python3
"""Bind seven grade-eight h7 rows with independent full N6 replays."""

import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade8-h7-seven-row-full47-necessary-binder-v2.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    paths = [BASE / "actual-image-curvature-fourform-grade8-h7-seven-row-full47-necessary-binder-v1.json"]
    paths += [BASE / f"actual-image-curvature-fourform-grade8-h7-row0-{output}-n6-independent-v1.json"
              for output in (296, 872, 10646, 386, 32771, 920, 38507)]
    old, a296, a872, a10646, a386, a32771, a920, a38507 = [json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in (old, a296, a872, a10646, a386, a32771, a920, a38507))
    assert old["selected_necessary_source_dimension_after_seven_h7_rows"] == 16
    for output, audit in ((296, a296), (872, a872), (10646, a10646), (386, a386), (32771, a32771), (920, a920), (38507, a38507)):
        assert [entry["raw_target_weight_columns"] for entry in audit["entries"]] == [57415, 110271, 57415, 110271]
        assert all(entry["unit_input_output"] == [0, output] and entry["all_rows_zero"]
                   for entry in audit["entries"])
        assert audit["direct_720_permutation_controls"] == 6
    result = {
        "schema": "p06-grade8-h7-seven-row-full47-necessary-binder-v2",
        "passed": True,
        "literal_rows": [[0, 296], [0, 872], [0, 10646], [0, 386], [0, 32771], [0, 920], [0, 38507]],
        "ranks_by_branch_after_h5": old["ranks_by_branch_after_h5"],
        "selected_necessary_source_dimension_after_seven_h7_rows": 16,
        "N6_independent_raw_columns_checked_per_row": 335372,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (*paths, Path(__file__))},
        "scope": "Seven selected full-47 h7 source rows with independent complete raw N6 replays and previously audited N4, N2, N0 vanishing. This is not full h7 coverage, a full selector or irreducibility.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
