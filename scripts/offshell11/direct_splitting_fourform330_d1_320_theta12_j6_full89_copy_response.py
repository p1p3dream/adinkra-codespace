#!/usr/bin/env python3
"""Stream the exact 89-channel j6 source/correction matrix in compact batches."""

import argparse
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import shutil
import sys


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta12_j5_guided_rows as old
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch
from direct_splitting_fourform330_d1_320_theta10_remaining_scalar_gate import pair, q

BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
MIN_FREE_BYTES = 15 * 2**30


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def target_rows(spinor):
    answer = []
    paths = []
    for typ, covectors in (("16", ((1, 1), (3, -1))),
                           ("128", ((0, 1),))):
        path = BASE / f"theta11_pair_j5_{typ}.json"
        paths.append(path)
        source = json.loads(path.read_text())
        assert source["passed"]
        expected = 24 if typ == "16" else 65
        assert len(source["exterior_pivot_rows"]) == expected
        for pivot in source["exterior_pivot_rows"]:
            radical = tuple(pivot["active"])
            active = tuple(pivot["radical"])
            mask, phase = batch.pair.mapped_mask(radical, active, spinor)
            assert mask.bit_count() == 11 and (mask & 65535).bit_count() == 6
            answer.append({"target_type": typ, "exterior_copy": pivot["copy"],
                           "physical_mask": mask, "physical_phase": phase,
                           "radical": list(radical), "active": list(active),
                           "w_covectors": covectors})
    assert len(answer) == 89
    return answer, paths


def query(targets, ext_type, branch, mode, source_degree,
          inverse_action, spinor, inverse_spinor, paction):
    forms = old.form_adapter(ext_type, branch)
    w = json.loads(batch.W.read_text())["highest_covectors"]
    physical = defaultdict(dict)
    for rowid, item in enumerate(targets):
        tmask = item["physical_mask"]
        for copy, sign in item["w_covectors"]:
            covector = w[item["target_type"]]["covector_rows"][copy]
            for flat, wr, wi in covector:
                a, alpha = divmod(flat, 32)
                if mode == "d0":
                    source = ((beta, beta, 1, tmask | (1 << beta))
                              for beta in range(32) if not tmask >> beta & 1)
                else:
                    source = ((rho, beta, psign, tmask ^ (1 << rho))
                              for rho, (beta, psign) in paction.items()
                              if tmask >> rho & 1)
                for slot, beta, psign, smask in source:
                    orientation = (-1 if (smask & ((1 << slot) - 1)).bit_count() & 1
                                   else 1)
                    for form, ar, ai in inverse_action[a, alpha, beta]:
                        cr = sign*orientation*psign*(wr*ar-wi*ai)
                        ci = sign*orientation*psign*(wr*ai+wi*ar)
                        if cr or ci:
                            old.add(physical[smask, form], rowid, cr, ci)
    result = defaultdict(lambda: defaultdict(dict))
    for (mask, form), rows in physical.items():
        radical = tuple(sorted(inverse_spinor[i][1] for i in range(32)
                               if mask >> i & 1 and inverse_spinor[i][0] == 0))
        active = tuple(sorted(inverse_spinor[i][1] for i in range(32)
                              if mask >> i & 1 and inverse_spinor[i][0] == 1))
        if len(radical) != source_degree:
            continue
        assert len(active) == (10 if mode == "momentum" else 12) - source_degree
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
    parser.add_argument("--kind", choices=("source", "correction"), required=True)
    parser.add_argument("--branch", choices=("36", "126", "84n"), required=True)
    parser.add_argument("--start", type=int, required=True)
    parser.add_argument("--count", type=int, default=8)
    args = parser.parse_args()
    free = shutil.disk_usage(ROOT).free
    if free < MIN_FREE_BYTES:
        raise RuntimeError(f"disk guard: free {free/2**30:.3f} GiB < 15 GiB")
    if args.kind == "source":
        assert args.branch in ("36", "126")
        path = BASE / f"theta10_source_highest_k6_{args.branch}.json"
        mode, degree = "momentum", 6
    elif args.branch == "84n":
        path = BASE / "theta12_source_highest_fast_k5_84.json"
        mode, degree = "d0", 7
    else:
        path = BASE / f"theta12_source_highest_fast_k6_{args.branch}.json"
        mode, degree = "d0", 6
    highest = json.loads(path.read_text())
    assert highest["passed"]
    total = len(highest["basis"])
    assert 0 <= args.start < total and 1 <= args.count <= total-args.start
    prepath = BASE / "theta12_lift_preflight.json"
    pre = json.loads(prepath.read_text())
    paction = {rho: (beta, psign)
               for beta, rho, psign in pre["momentum_active_spinor_entries"]}
    spinor, inverse_spinor = old.source_maps()
    targets, pair_paths = target_rows(spinor)
    _, inverse_action = batch.probe.actions()
    ext_type = "84" if args.branch == "84n" else args.branch
    query_rows = query(targets, ext_type, args.branch, mode, degree,
                       inverse_action, spinor, inverse_spinor, paction)
    chosen = highest["basis"][args.start:args.start+args.count]
    if args.branch == "84n":
        chosen = [
            [[active, radical,
              -(q(coefficient) if isinstance(coefficient, list)
                else Fraction(coefficient))]
             for radical, active, coefficient in vector]
            for vector in chosen
        ]
    values = old.evaluate(query_rows, ext_type, chosen, len(targets))
    report = {
        "schema": "direct-splitting-fourform330-theta12-j6-full89-copy-response-v1",
        "passed": True,
        "kind": args.kind,
        "branch": args.branch,
        "mode": mode,
        "source_radical_degree": degree,
        "start": args.start,
        "count": args.count,
        "total_highest_copies": total,
        "target_rows": targets,
        "query_support": sum(len(rows) for rows in query_rows.values()),
        "basis_supports": [len(vector) for vector in chosen],
        "responses": [[[pair(value) for value in row] for row in column]
                      for column in values],
        "disk_free_before_gib": round(free/2**30, 3),
        "bindings": {str(p.relative_to(ROOT)): digest(p)
                     for p in (path, prepath, *pair_paths, batch.W, batch.PHASE)},
        "boundary": (
            "89 selected physical j6 coordinates in W16 copy1-copy3 and W128 "
            "copy0. Full 42-source/correction quotient requires a separate "
            "exact join and target-coordinate injectivity proof."
        ),
    }
    output = BASE / f"theta12_j6_full89_{args.kind}_{args.branch}_copy{args.start:02d}_{args.count:02d}_v1.json"
    output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(output.relative_to(ROOT)),
                      "sha256": digest(output), "copies": args.count,
                      "nonzero": sum(any(value for row in column for value in row)
                                     for column in values),
                      "free_gib": round(shutil.disk_usage(ROOT).free/2**30, 3)}))


if __name__ == "__main__":
    main()
