#!/usr/bin/env python3
"""Stream missing k6 84p/84n source responses on 89 selected j6 channels."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import shutil
import sys


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta12_j6_full89_copy_response as prior
import direct_splitting_fourform330_d1_320_theta12_j5_guided_rows as old
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch
from direct_splitting_fourform330_d1_320_theta10_remaining_scalar_gate import pair

BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
MIN_FREE_BYTES = 15 * 2**30


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--branch", choices=("84p", "84n"), required=True)
    parser.add_argument("--start", type=int, required=True)
    parser.add_argument("--count", type=int, default=8)
    args = parser.parse_args()
    assert 0 <= args.start < 32 and 1 <= args.count <= 32-args.start
    free = shutil.disk_usage(ROOT).free
    if free < MIN_FREE_BYTES:
        raise RuntimeError(f"disk guard: free {free/2**30:.3f} GiB < 15 GiB")
    highest_path = BASE / "theta10_source_highest_k6_84.json"
    highest = json.loads(highest_path.read_text())
    assert highest["passed"] and len(highest["basis"]) >= 32
    prepath = BASE / "theta12_lift_preflight.json"
    pre = json.loads(prepath.read_text())
    paction = {rho: (beta, psign)
               for beta, rho, psign in pre["momentum_active_spinor_entries"]}
    spinor, inverse_spinor = old.source_maps()
    targets, pair_paths = prior.target_rows(spinor)
    _, inverse_action = batch.probe.actions()
    query_rows = prior.query(targets, "84", args.branch, "momentum", 6,
                             inverse_action, spinor, inverse_spinor, paction)
    chosen = highest["basis"][args.start:args.start+args.count]
    values = old.evaluate(query_rows, "84", chosen, len(targets))
    report = {
        "schema": "direct-splitting-fourform330-theta12-j6-full89-source84-copy-response-v1",
        "passed": True,
        "kind": "source",
        "branch": args.branch,
        "mode": "momentum",
        "source_radical_degree": 6,
        "start": args.start,
        "count": args.count,
        "total_highest_copies": 32,
        "target_rows": targets,
        "query_support": sum(len(rows) for rows in query_rows.values()),
        "basis_supports": [len(vector) for vector in chosen],
        "responses": [[[pair(value) for value in row] for row in column]
                      for column in values],
        "disk_free_before_gib": round(free/2**30, 3),
        "bindings": {str(path.relative_to(ROOT)): digest(path)
                     for path in (highest_path, prepath, *pair_paths,
                                  batch.W, batch.PHASE)},
        "boundary": "Only k6 84p/84n source copies on selected 89 j6 invariant channels. No full target or first-lift claim.",
    }
    output = BASE / f"theta12_j6_full89_source_{args.branch}_copy{args.start:02d}_{args.count:02d}_v1.json"
    output.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")
    print(json.dumps({"receipt":str(output.relative_to(ROOT)),
                      "sha256":digest(output),"copies":len(values),
                      "nonzero":sum(any(value for row in column for value in row)
                                    for column in values),
                      "free_gib":round(free/2**30,3)}))


if __name__ == "__main__":
    main()
