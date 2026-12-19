#!/usr/bin/env python3
"""Stream exact k7 source copies onto the 44 selected theta11 j7 masks."""

import argparse
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
import shutil
import sys


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta12_j7_j5scalar_copy_response_12p as prior
import direct_splitting_fourform330_d1_320_theta12_j5_guided_rows as old
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch
from direct_splitting_fourform330_d1_320_theta10_remaining_scalar_gate import pair

BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
MIN_FREE_BYTES = 15 * 2**30
SOURCE_TYPES = {"36": ("36", 15), "84p": ("84", 20),
                "84n": ("84", 20), "126": ("126", 23)}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def query(masks, typ, branch, inverse_action, spinor, inverse_spinor, paction):
    forms = old.form_adapter(typ, branch)
    covectors = json.loads(batch.W.read_text())["highest_covectors"]["16"]["covector_rows"]
    physical = defaultdict(dict)
    for rowid, item in enumerate(masks):
        target = item["physical_mask"]
        for sign, covector in ((1, covectors[0]), (-1, covectors[2])):
            for flat, wr, wi in covector:
                a, alpha = divmod(flat, 32)
                for rho, (beta, momentum_sign) in paction.items():
                    if not target >> rho & 1:
                        continue
                    source_mask = target ^ (1 << rho)
                    orientation = (-1 if (source_mask & ((1 << rho)-1)).bit_count() & 1
                                   else 1)
                    for form, ar, ai in inverse_action[a, alpha, beta]:
                        cr = sign*orientation*momentum_sign*(wr*ar-wi*ai)
                        ci = sign*orientation*momentum_sign*(wr*ai+wi*ar)
                        if cr or ci:
                            old.add(physical[source_mask, form], rowid, cr, ci)
    result = defaultdict(lambda: defaultdict(dict))
    for (mask, form), rows in physical.items():
        radical = tuple(sorted(inverse_spinor[i][1] for i in range(32)
                               if mask >> i & 1 and inverse_spinor[i][0] == 0))
        active = tuple(sorted(inverse_spinor[i][1] for i in range(32)
                              if mask >> i & 1 and inverse_spinor[i][0] == 1))
        if len(radical) != 7:
            continue
        assert len(active) == 3
        check, phase = batch.pair.mapped_mask(radical, active, spinor)
        assert check == mask
        for ext, er, ei in forms.get(form, ()):
            for rowid, (cr, ci) in rows.items():
                fr, fi = batch.multiply(phase, (er, ei))
                qr, qi = batch.multiply((fr, fi), (cr, ci))
                old.add(result[ext][radical, active], rowid, qr, qi)
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--branch", choices=SOURCE_TYPES, required=True)
    parser.add_argument("--start", type=int, required=True)
    parser.add_argument("--count", type=int, default=8)
    args = parser.parse_args()
    free = shutil.disk_usage(ROOT).free
    if free < MIN_FREE_BYTES:
        raise RuntimeError(f"disk guard: free {free/2**30:.3f} GiB < 15 GiB")
    typ, needed = SOURCE_TYPES[args.branch]
    assert 0 <= args.start < needed and 1 <= args.count <= needed-args.start
    highest_path = BASE / f"theta10_source_highest_k7_{typ}.json"
    highest = json.loads(highest_path.read_text())
    assert highest["passed"] and len(highest["basis"]) >= needed
    prepath = BASE / "theta12_lift_preflight.json"
    pre = json.loads(prepath.read_text())
    paction = {rho: (beta, sign) for beta, rho, sign
               in pre["momentum_active_spinor_entries"]}
    spinor, inverse_spinor = old.source_maps()
    masks, target_path = prior.target_masks(spinor)
    _, inverse_action = batch.probe.actions()
    query_rows = query(masks, typ, args.branch, inverse_action,
                       spinor, inverse_spinor, paction)
    chosen = highest["basis"][args.start:args.start+args.count]
    values = old.evaluate(query_rows, typ, chosen, len(masks))
    report = {
        "schema": "direct-splitting-fourform330-theta12-j7-full42-source-copy-response-v1",
        "passed": True,
        "kind": "source",
        "branch": args.branch,
        "external_type": typ,
        "mode": "momentum",
        "source_radical_degree": 7,
        "start": args.start,
        "count": args.count,
        "needed_copies": needed,
        "target_masks": masks,
        "query_support": sum(len(rows) for rows in query_rows.values()),
        "basis_supports": [len(vector) for vector in chosen],
        "responses": [[[pair(value) for value in row] for row in column]
                      for column in values],
        "disk_free_before_gib": round(free/2**30, 3),
        "bindings": {str(path.relative_to(ROOT)): digest(path)
                     for path in (highest_path, prepath, target_path,
                                  batch.W, batch.PHASE)},
        "boundary": "Only k7 source highest copies on 44 selected j7 physical masks in the W16 copy0-minus-copy2 covector. This is a source column, not a full leading solution or lift verdict.",
    }
    output = BASE / f"theta12_j7_full42_source_{args.branch}_copy{args.start:02d}_{args.count:02d}_v1.json"
    output.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")
    print(json.dumps({"receipt": str(output.relative_to(ROOT)),
                      "sha256": digest(output), "copies": len(values),
                      "nonzero": sum(any(value for row in column for value in row)
                                     for column in values),
                      "free_gib": round(free/2**30, 3)}))


if __name__ == "__main__":
    main()
