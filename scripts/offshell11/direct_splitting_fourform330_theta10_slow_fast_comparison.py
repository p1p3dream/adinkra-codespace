#!/usr/bin/env python3
"""Compare completed Fraction and CRT highest bases without loading them jointly."""

import hashlib
import json
import subprocess
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
DIR = ROOT / "results/direct_splitting_fourform330_d1_20261031"


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def basis_sha(path):
    proc = subprocess.Popen(["/usr/bin/jq", "-c", ".basis", str(path)], stdout=subprocess.PIPE)
    h = hashlib.sha256()
    for chunk in iter(lambda: proc.stdout.read(1024 * 1024), b""):
        h.update(chunk)
    assert proc.wait() == 0
    return h.hexdigest()


def main():
    entries = []
    for label in ("k4_84", "k5_126"):
        slow = DIR / f"theta10_source_highest_{label}.json"
        fast = DIR / f"theta10_source_highest_fast_{label}.json"
        with slow.open() as f:
            a = json.load(f)
        with fast.open() as f:
            b = json.load(f)
        keys = ("external_type", "radical_degree", "weight_columns", "raising_rows", "rank", "multiplicity", "passed")
        assert all(a[k] == b[k] for k in keys)
        assert a["passed"] is True and b["passed"] is True
        assert len(a["basis"]) == len(b["basis"]) == a["multiplicity"]
        del a, b
        ah, bh = basis_sha(slow), basis_sha(fast)
        assert ah == bh
        entries.append({"label": label, "slow_sha256": sha(slow), "fast_sha256": sha(fast),
                        "ordered_basis_sha256": ah, "same_ordered_basis": True})
    result = {"schema": "theta10_fraction_crt_highest_comparison_v1", "passed": True,
              "scope": "Two completed slow Fraction controls and fast CRT highest bases; no theta12 k5 lift claim.",
              "entries": entries}
    out = DIR / "theta10_fraction_crt_highest_comparison.json"
    out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(out, sha(out))


if __name__ == "__main__":
    main()
