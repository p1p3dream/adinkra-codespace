#!/usr/bin/env python3
"""Bounded j6 preadjoint test on five exact j4 scalar source directions."""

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
from direct_splitting_fourform330_d1_320_theta10_remaining_scalar_gate import pair, q, row_rank

BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def target_masks(spinor):
    path = BASE / "theta11_pair_j5_16.json"
    target = json.loads(path.read_text())
    assert target["passed"] and len(target["exterior_pivot_rows"]) == 24
    masks = []
    seen = set()
    for seed in target["exterior_pivot_rows"][:4]:
        radical = set(seed["radical"])
        active = set(seed["active"])
        for moved in sorted(active - radical):
            r = tuple(sorted(radical | {moved}))
            a = tuple(sorted(active - {moved}))
            mask, _ = batch.pair.mapped_mask(r, a, spinor)
            assert mask.bit_count() == 11 and (mask & 65535).bit_count() == 6
            if mask not in seen:
                seen.add(mask)
                masks.append({"moved_abstract_spinor": moved,
                              "physical_mask": mask,
                              "radical": list(r), "active": list(a)})
    assert len(masks) == 16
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
        if len(radical) != 6:
            continue
        assert len(active) == (10 if mode == "momentum" else 12) - 6
        check, phase = batch.pair.mapped_mask(radical, active, spinor)
        assert check == mask
        for ext, er, ei in forms.get(form, ()):
            for rowid, (cr, ci) in rows.items():
                fr, fi = batch.multiply(phase, (er, ei))
                qr, qi = batch.multiply((fr, fi), (cr, ci))
                old.add(result[ext][radical, active], rowid, qr, qi)
    return result


def combined_basis(basis, weights):
    out = defaultdict(Fraction)
    for copy, weight in weights.items():
        if not weight:
            continue
        for radical, active, coefficient in basis[copy]:
            key = tuple(radical), tuple(active)
            out[key] += weight * (q(coefficient) if isinstance(coefficient, list)
                                  else Fraction(coefficient))
    return [[list(radical), list(active), value]
            for (radical, active), value in out.items() if value]


def rank_columns(columns):
    flat = [[value for pair_ in column for value in pair_] for column in columns]
    return row_rank(flat)[0]


def main():
    source_path = BASE / "theta10_source_highest_k6_84.json"
    correction_path = BASE / "theta12_source_highest_fast_k6_84.json"
    kernel_path = BASE / "theta12_full_j5_exact_source_kernel_v2.tsv"
    correction_coeff_path = BASE / "theta12_full_j5_exact_source_kernel_v2.tsv.corrections"
    relation_path = BASE / "theta10_j0123_lift_relation_basis.json"
    preflight_path = BASE / "theta12_lift_preflight.json"
    source = json.loads(source_path.read_text())
    correction = json.loads(correction_path.read_text())
    relations = json.loads(relation_path.read_text())
    assert source["passed"] and correction["passed"] and relations["passed"]
    assert kernel_path.read_text() == (BASE / "theta12_full_j5_exact_source_kernel_v1.tsv").read_text()
    correction_lines = {
        int(line.split()[0]): line.split()[1:]
        for line in correction_coeff_path.read_text().splitlines()[1:]
    }
    spinor, inverse_spinor = old.source_maps()
    masks, pair_path = target_masks(spinor)
    _, inverse_action = batch.probe.actions()
    pre = json.loads(preflight_path.read_text())
    paction = {rho: (beta, psign)
               for beta, rho, psign in pre["momentum_active_spinor_entries"]}
    assert len(paction) == 16
    qm = query(masks, "momentum", inverse_action, spinor, inverse_spinor, paction)
    qd = query(masks, "d0", inverse_action, spinor, inverse_spinor, paction)

    source_labels = [tuple(label) for label in relations["source_labels"]]
    source_vectors = []
    correction_vectors = []
    for free in range(17, 22):
        source_weights = defaultdict(Fraction)
        for index, value in relations["fifty_joint_relations"][free]:
            assert index >= 249
            for src, coefficient in relations["p0_kernel_vectors"][index - 249]:
                k, typ, branch, copy = source_labels[src]
                if k == 6:
                    assert (typ, branch) == ("84", "84n")
                    source_weights[copy] += q(value) * q(coefficient)
        source_vectors.append(combined_basis(source["basis"], source_weights))
        correction_weights = defaultdict(Fraction)
        for item in correction_lines[free]:
            column_text, value_text = item.split(":")
            column = int(column_text)
            if column >= 432:
                assert 517 <= column <= 567
                correction_weights[column - 517] += Fraction(value_text)
        correction_vectors.append(combined_basis(correction["basis"], correction_weights))
    momentum_values = old.evaluate(qm, "84", source_vectors, len(masks))
    correction_values = old.evaluate(qd, "84", correction_vectors, len(masks))
    combined = [
        [[a + b for a, b in zip(x, y)]
         for x, y in zip(momentum_values[i], correction_values[i])]
        for i in range(5)
    ]
    report = {
        "schema": "direct-splitting-fourform330-theta12-j6-j4scalar-guided-v1",
        "passed": True,
        "target_masks": masks,
        "target_w320_covector_difference": "highest16 copy0 minus copy2",
        "source_supports": [len(x) for x in source_vectors],
        "correction_supports": [len(x) for x in correction_vectors],
        "query_supports": {"momentum": sum(len(rows) for rows in qm.values()),
                           "d0": sum(len(rows) for rows in qd.values())},
        "five_j4_source_relation_indices": list(range(17, 22)),
        "momentum_values": [[[pair(v) for v in row] for row in column]
                            for column in momentum_values],
        "correction_values": [[[pair(v) for v in row] for row in column]
                              for column in correction_values],
        "combined_values": [[[pair(v) for v in row] for row in column]
                            for column in combined],
        "combined_rank": rank_columns(combined),
        "bindings": {str(path.relative_to(ROOT)): digest(path) for path in
                     (source_path, correction_path, kernel_path,
                      correction_coeff_path, relation_path, preflight_path,
                      pair_path, batch.W, batch.PHASE)},
        "boundary": (
            "Six source-guided j6 masks and one W320 covector difference on "
            "five displayed j4-scalar necessary source directions. Not a "
            "complete j6 target, k7 correction quotient or first-lift verdict."
        ),
    }
    out = BASE / "theta12_j6_j4scalar_guided_expanded_v1.json"
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(out.relative_to(ROOT)),
                      "sha256": digest(out), "rank": report["combined_rank"],
                      "source_supports": report["source_supports"],
                      "correction_supports": report["correction_supports"]}))


if __name__ == "__main__":
    main()
