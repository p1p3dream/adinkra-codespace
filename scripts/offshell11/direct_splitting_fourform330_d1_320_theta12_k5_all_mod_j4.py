#!/usr/bin/env python3
"""One-prime all-branch theta12 k5 j4 correction-image triage."""

from hashlib import sha256
import json
from pathlib import Path

from direct_splitting_fourform330_d1_320_theta12_k5_mod_j4_preflight import rank

DIR = Path("results/direct_splitting_fourform330_d1_20261031")
P = 65521


def sha(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    image, defects, trace, inputs = [], None, [], {}
    for branch in ("36", "84p", "84n", "126"):
        path = DIR / f"theta12_k5_{branch}_mod_j4_image_v2.json"
        data = json.loads(path.read_text())
        assert data["passed"] and data["prime"] == P and data["target_real_rows"] == 356
        if defects is None:
            defects = data["defect_columns_mod"]
        else:
            assert defects == data["defect_columns_mod"]
        image += data["image_columns_mod"]
        inputs[branch] = sha(path)
        trace.append({"through": branch, "columns": len(image),
                      "rank": rank(image, P),
                      "rank_plus_one": rank(image + defects[:1], P),
                      "rank_plus_two": rank(image + defects, P)})
    result = {"schema": "theta12_k5_all_mod_j4_v1", "passed": True,
              "prime": P, "target_real_rows": 356, "prefix": trace,
              "input_sha256": inputs,
              "boundary": "One-prime all-branch modular triage only. Exact source bases, characteristic-zero j4 membership, alternate lower corrections, off-support target grades, and full first lift remain open."}
    out = DIR / "theta12_k5_all_mod_j4.json"
    out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(out, sha(out), trace)


if __name__ == "__main__":
    main()
