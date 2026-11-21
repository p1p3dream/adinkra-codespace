#!/usr/bin/env python3
"""Stream exact j6 copy responses for the whole 42D source-rowspace gate."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta12_j6_j4scalar_guided_expanded as guided
import direct_splitting_fourform330_d1_320_theta12_j5_guided_rows as old
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch
from direct_splitting_fourform330_d1_320_theta10_remaining_scalar_gate import pair

BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--kind", choices=("source", "correction"), required=True)
    parser.add_argument("--start", type=int, required=True)
    parser.add_argument("--count", type=int, default=8)
    args = parser.parse_args()
    total = 32 if args.kind == "source" else 51
    assert 0 <= args.start < total and 1 <= args.count <= total - args.start
    path = BASE / ("theta10_source_highest_k6_84.json" if args.kind == "source"
                   else "theta12_source_highest_fast_k6_84.json")
    highest = json.loads(path.read_text())
    assert highest["passed"] and len(highest["basis"]) == total
    prepath = BASE / "theta12_lift_preflight.json"
    pre = json.loads(prepath.read_text())
    paction = {rho: (beta, psign)
               for beta, rho, psign in pre["momentum_active_spinor_entries"]}
    spinor, inverse_spinor = old.source_maps()
    masks, pair_path = guided.target_masks(spinor)
    assert len(masks) == 16
    _, inverse_action = batch.probe.actions()
    mode = "momentum" if args.kind == "source" else "d0"
    query = guided.query(masks, mode, inverse_action,
                         spinor, inverse_spinor, paction)
    values = old.evaluate(query, "84",
                          highest["basis"][args.start:args.start + args.count],
                          len(masks))
    report = {
        "schema": "direct-splitting-fourform330-theta12-j6-all42-copy-response-v1",
        "passed": True,
        "kind": args.kind,
        "mode": mode,
        "start": args.start,
        "count": args.count,
        "target_masks": masks,
        "query_support": sum(len(rows) for rows in query.values()),
        "basis_supports": [len(v) for v in highest["basis"][args.start:args.start+args.count]],
        "responses": [[[pair(value) for value in row] for row in column]
                      for column in values],
        "bindings": {str(p.relative_to(ROOT)): digest(p) for p in
                     (path, prepath, pair_path, batch.W, batch.PHASE)},
        "boundary": "Sixteen selected j6 masks and one W320 covector difference; no full target claim.",
    }
    output = BASE / f"theta12_j6_all42_{args.kind}_copy{args.start:02d}_{args.count:02d}_v1.json"
    output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(output.relative_to(ROOT)),
                      "sha256": digest(output),
                      "nonzero": sum(any(value for row in column for value in row)
                                     for column in values)}))


if __name__ == "__main__":
    main()
