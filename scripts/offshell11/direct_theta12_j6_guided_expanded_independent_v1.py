#!/usr/bin/env python3
"""Independent exact 16-mask j6 quotient rank and one physical action cell."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import direct_theta12_k7_preadjoint_radical_identity_independent_v1 as preadjoint
import direct_splitting_fourform330_d1_320_theta12_j5_guided_rows as old
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
GUIDED = BASE / "theta12_j6_j4scalar_guided_expanded_v1.json"
NULL = BASE / "theta12_j6_j4scalar_nullspace_expanded_v1.json"
CORRECTION_NULL = BASE / "theta12_full_j5_exact_source_kernel_v3.tsv.correction_null"
PREADJOINT = BASE / "theta12_k7_preadjoint_radical_identity_independent_v1.json"
OUT = BASE / "theta12_j6_guided_expanded_independent_v1.json"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def rank(rows):
    a = [list(row) for row in rows]
    k = 0
    for col in range(len(a[0]) if a else 0):
        hit = next((i for i in range(k, len(a)) if a[i][col]), None)
        if hit is None:
            continue
        a[k], a[hit] = a[hit], a[k]
        pivot = a[k][col]
        for i in range(k + 1, len(a)):
            if a[i][col]:
                factor = a[i][col] / pivot
                a[i] = [x - factor * y for x, y in zip(a[i], a[k])]
        k += 1
    return k


def flat(column):
    return [Fraction(*component) for pair in column for component in pair]


def direct_action_cell(mask_item):
    spinor, inverse_spinor = old.source_maps()
    target_mask = mask_item["physical_mask"]
    check, _ = batch.pair.mapped_mask(mask_item["radical"], mask_item["active"], spinor)
    assert check == target_mask
    assert target_mask.bit_count() == 11 and (target_mask & 65535).bit_count() == 6
    _, action = batch.probe.actions()
    forms, _ = preadjoint.forms("84n", 3)
    w = json.loads(preadjoint.W.read_text())["highest_covectors"]["16"]["covector_rows"]
    sought = ((0, 2, 3, 7, 11, 13), (1, 4, 5, 8, 10, 12))
    value = [0, 0]
    hits = 0
    for sign, covector in ((1, w[0]), (-1, w[2])):
        for flat_index, wr, wi in covector:
            a, alpha = divmod(flat_index, 32)
            for beta in range(32):
                if target_mask >> beta & 1:
                    continue
                source_mask = target_mask | (1 << beta)
                radical = tuple(sorted(inverse_spinor[i][1] for i in range(32)
                                       if source_mask >> i & 1 and inverse_spinor[i][0] == 0))
                active = tuple(sorted(inverse_spinor[i][1] for i in range(32)
                                      if source_mask >> i & 1 and inverse_spinor[i][0] == 1))
                if (radical, active) != sought:
                    continue
                orientation = -1 if (source_mask & ((1 << beta) - 1)).bit_count() % 2 else 1
                check, phase = batch.pair.mapped_mask(radical, active, spinor)
                assert check == source_mask
                for form, ar, ai in action[a, alpha, beta]:
                    for ext, er, ei in forms.get(form, ()):
                        if ext != 0:
                            continue
                        cr, ci = wr * ar - wi * ai, wr * ai + wi * ar
                        qr, qi = er * cr - ei * ci, er * ci + ei * cr
                        fr, fi = batch.multiply(phase, (qr, qi))
                        value[0] += sign * orientation * fr
                        value[1] += sign * orientation * fi
                        hits += 1
    assert value == [-7744, 0] and hits == 352
    return {"target_mask": target_mask, "external_form_index": 0,
            "source_abstract_radical": list(sought[0]),
            "source_abstract_active": list(sought[1]),
            "projected_preadjoint_value": value, "contributing_paths": hits}


def main():
    assert not OUT.exists()
    guided, null, pre = [json.loads(path.read_text()) for path in (GUIDED, NULL, PREADJOINT)]
    assert guided["passed"] and null["passed"] and pre["passed"]
    for record in (guided, null):
        for name, digest in record["bindings"].items():
            assert sha(ROOT / name) == digest
    assert guided["target_masks"] == null["selected_target_masks"]
    assert len(guided["target_masks"]) == 16
    assert guided["five_j4_source_relation_indices"] == [17, 18, 19, 20, 21]
    assert guided["combined_rank"] == 5
    for momentum, correction, combined in zip(guided["momentum_values"],
                                               guided["correction_values"],
                                               guided["combined_values"]):
        for m, c, d in zip(momentum, correction, combined):
            assert [Fraction(*m[0]) + Fraction(*c[0]),
                    Fraction(*m[1]) + Fraction(*c[1])] == [Fraction(*d[0]), Fraction(*d[1])]
    source = [flat(column) for column in guided["combined_values"]]
    null_rows = [flat(column) for column in null["null_values"]]
    assert len(source) == 5 and len(null_rows) == 8
    assert all(len(row) == 32 for row in source + null_rows)
    assert null["source_values"] == guided["combined_values"]
    assert rank(source) == 5 and rank(null_rows) == 3 and rank(null_rows + source) == 8
    assert null["selected_null_rank"] == 3
    assert null["selected_null_plus_five_source_rank"] == 8
    assert null["selected_source_quotient_rank"] == 5
    lines = CORRECTION_NULL.read_text().splitlines()
    assert lines[0] == "82 633 1200" and len(lines) == 83
    labels = []
    for line in lines[1:]:
        parts = line.split()
        if any(517 <= int(item.split(":")[0]) <= 567 for item in parts[1:]):
            labels.append(int(parts[0]))
    assert labels == null["correction_null_active_labels"] == list(range(560, 568))
    assert all(item["radical_beta_preadjoint_nonzero"] == 0 for item in pre["sectors"])
    action = direct_action_cell(guided["target_masks"][0])
    report = {
        "schema": "direct-theta12-j6-guided-expanded-independent-v1",
        "passed": True,
        "target_masks": 16,
        "prior_correction_null_dimension": 82,
        "selected_correction_null_rank": 3,
        "selected_five_source_rank": 5,
        "selected_joint_rank": 8,
        "selected_source_quotient_rank": 5,
        "k7_preadjoint_zero_all_branches": True,
        "independent_physical_action_cell": action,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                          (GUIDED, NULL, CORRECTION_NULL, PREADJOINT, preadjoint.W, preadjoint.ACTION)},
        "scope": "Exact 16-mask selected-row rank replay from bound producer response vectors, plus one independently reconstructed physical P320/Hodge/R-J preadjoint cell and universal k7 radial-beta zero identity. Five displayed j4 scalar directions have quotient rank5 against all prior correction-null directions on these selected rows only. Other source mixtures, full j6 target and complete first lift remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
