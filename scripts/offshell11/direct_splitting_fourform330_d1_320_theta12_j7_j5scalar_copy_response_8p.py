#!/usr/bin/env python3
"""Selected j7 response of two j5 scalar sources and k7/84n corrections."""

import argparse
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta12_j5_guided_rows as old
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch
from direct_splitting_fourform330_d1_320_theta10_remaining_scalar_gate import pair, q

BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def target_masks(spinor):
    path = BASE / "theta11_pair_j5_16.json"
    target = json.loads(path.read_text())
    masks, seen = [], set()
    for seed in target["exterior_pivot_rows"][:8]:
        radical = set(seed["active"])
        active = set(seed["radical"])
        for moved in sorted(active - radical):
            r = tuple(sorted(radical | {moved}))
            a = tuple(sorted(active - {moved}))
            mask, _ = batch.pair.mapped_mask(r, a, spinor)
            assert mask.bit_count() == 11 and (mask & 65535).bit_count() == 7
            if mask not in seen:
                seen.add(mask)
                masks.append({"physical_mask": mask, "radical": list(r),
                              "active": list(a), "moved_abstract_spinor": moved})
    assert len(masks) == 27
    return masks, path


def query(masks, mode, inverse_action, spinor, inverse_spinor, paction):
    forms = old.form_adapter("84", "84n")
    w = json.loads(batch.W.read_text())
    covectors = w["highest_covectors"]["16"]["covector_rows"]
    physical = defaultdict(dict)
    for rowid, item in enumerate(masks):
        tmask = item["physical_mask"]
        for sign, covector in ((1, covectors[0]), (-1, covectors[2])):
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
                        cr = sign * orientation * psign * (wr * ar - wi * ai)
                        ci = sign * orientation * psign * (wr * ai + wi * ar)
                        if cr or ci:
                            old.add(physical[smask, form], rowid, cr, ci)
    result = defaultdict(lambda: defaultdict(dict))
    for (mask, form), rows in physical.items():
        radical = tuple(sorted(inverse_spinor[i][1] for i in range(32)
                               if mask >> i & 1 and inverse_spinor[i][0] == 0))
        active = tuple(sorted(inverse_spinor[i][1] for i in range(32)
                              if mask >> i & 1 and inverse_spinor[i][0] == 1))
        if len(radical) != 7:
            continue
        assert len(active) == (10 if mode == "momentum" else 12) - 7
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
    parser.add_argument("--start", type=int, default=0)
    parser.add_argument("--count", type=int, default=8)
    args = parser.parse_args()
    total = 2 if args.kind == "source" else 47
    assert 0 <= args.start < total and 1 <= args.count <= total - args.start
    source_path = BASE / "theta10_source_highest_k7_84.json"
    correction_path = BASE / "theta12_source_highest_fast_k5_84.json"
    relation_path = BASE / "theta10_j0123_lift_relation_basis.json"
    prepath = BASE / "theta12_lift_preflight.json"
    pre = json.loads(prepath.read_text())
    paction = {rho: (beta, psign) for beta, rho, psign
               in pre["momentum_active_spinor_entries"]}
    spinor, inverse_spinor = old.source_maps()
    masks, pair_path = target_masks(spinor)
    _, inverse_action = batch.probe.actions()
    mode = "momentum" if args.kind == "source" else "d0"
    query_rows = query(masks, mode, inverse_action, spinor,
                       inverse_spinor, paction)
    if args.kind == "source":
        highest = json.loads(source_path.read_text())
        relations = json.loads(relation_path.read_text())
        labels = [tuple(x) for x in relations["source_labels"]]
        vectors = []
        for free in range(30, 32):
            weights = defaultdict(Fraction)
            for index, value in relations["fifty_joint_relations"][free]:
                assert index >= 249
                for src, coefficient in relations["p0_kernel_vectors"][index-249]:
                    k, typ, branch, copy = labels[src]
                    if k == 7:
                        assert (typ, branch) == ("84", "84n")
                        weights[copy] += q(value) * q(coefficient)
            vectors.append(None)
            combined = defaultdict(Fraction)
            for copy, weight in weights.items():
                for radical, active, coefficient in highest["basis"][copy]:
                    combined[tuple(radical), tuple(active)] += weight * (
                        q(coefficient) if isinstance(coefficient, list)
                        else Fraction(coefficient))
            vectors[-1] = [[list(radical), list(active), coefficient]
                           for (radical, active), coefficient in combined.items()
                           if coefficient]
        chosen = vectors[args.start:args.start+args.count]
        inputs = (source_path, relation_path)
    else:
        highest = json.loads(correction_path.read_text())
        assert len(highest["basis"]) == 47
        chosen = [
            [[active, radical,
              -(q(coefficient) if isinstance(coefficient, list)
                else Fraction(coefficient))]
             for radical, active, coefficient in highest["basis"][copy]]
            for copy in range(args.start, args.start+args.count)
        ]
        inputs = (correction_path,)
    values = old.evaluate(query_rows, "84", chosen, len(masks))
    report = {
        "schema": "direct-splitting-fourform330-theta12-j7-j5scalar-copy-response-v1",
        "passed": True,
        "kind": args.kind,
        "mode": mode,
        "start": args.start,
        "count": args.count,
        "target_masks": masks,
        "query_support": sum(len(rows) for rows in query_rows.values()),
        "basis_supports": [len(vector) for vector in chosen],
        "responses": [[[pair(value) for value in row] for row in column]
                      for column in values],
        "bindings": {str(path.relative_to(ROOT)): digest(path) for path in
                     (*inputs, prepath, pair_path, batch.W, batch.PHASE)},
        "boundary": (
            "Twenty-seven selected j7 masks, two displayed j5-scalar source "
            "directions, and k7/84n corrections. Other source directions, "
            "other correction channels and full j7 target remain open."
        ),
    }
    output = BASE / f"theta12_j7_j5scalar_8p_{args.kind}_copy{args.start:02d}_{args.count:02d}_v1.json"
    output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(output.relative_to(ROOT)),
                      "sha256": digest(output),
                      "nonzero_columns": sum(any(value for row in column for value in row)
                                             for column in values)}))


if __name__ == "__main__":
    main()
