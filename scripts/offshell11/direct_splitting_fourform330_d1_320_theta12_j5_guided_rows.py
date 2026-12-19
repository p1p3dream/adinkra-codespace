#!/usr/bin/env python3
"""Seven source-guided j5 target rows for a bounded first-lift quotient gate."""

from collections import defaultdict
import argparse
from fractions import Fraction
from hashlib import sha256
import itertools
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta10_adjoint_preflight as extops
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch
import direct_splitting_fourform330_d1_320_theta10_momentum_pullback as momentum
from direct_splitting_fourform330_d1_320_theta10_remaining_scalar_gate import row_rank, determinant, pair, q

BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
BRANCHES = (("36", "36"), ("84", "84p"), ("84", "84n"), ("126", "126"))


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def add(out, key, re, im):
    old = out.get(key, (0, 0))
    new = (old[0] + re, old[1] + im)
    if any(new):
        out[key] = new
    else:
        out.pop(key, None)


def source_maps():
    phase = json.loads(batch.PHASE.read_text())["abstract_spinor_phase_from_physical"]
    g, c, _ = batch.scalar.frame()
    spinor = batch.image.spinor_maps(g, c, phase, batch.cd.charge_dual())
    inverse = {physical: (factor, abstract)
               for factor in range(2)
               for abstract, (physical, _) in enumerate(spinor[factor])}
    assert len(inverse) == 32
    return spinor, inverse


def target_masks(spinor, pivot_count=1):
    pair_path = BASE / "theta11_pair_j4_16.json"
    target = json.loads(pair_path.read_text())
    masks = []
    seen = set()
    for seed in target["exterior_pivot_rows"][:pivot_count]:
        radical = set(seed["radical"])
        active = set(seed["active"])
        for moved in sorted(active - radical):
            new_radical = tuple(sorted(radical | {moved}))
            new_active = tuple(sorted(active - {moved}))
            mask, _ = batch.pair.mapped_mask(new_radical, new_active, spinor)
            assert mask.bit_count() == 11 and (mask & 65535).bit_count() == 5
            if mask in seen:
                continue
            seen.add(mask)
            masks.append({"moved_abstract_spinor": moved, "physical_mask": mask,
                          "radical": list(new_radical), "active": list(new_active)})
    assert len(masks) >= 7
    return masks, pair_path


def form_adapter(typ, branch):
    length = {"36": 2, "84": 3, "126": 4}[typ]
    exts = list(itertools.combinations(range(9), length))
    indices = {ext: i for i, ext in enumerate(exts)}
    forms = defaultdict(list)
    for ext in exts:
        paired, scale = batch.image.inverse_form_metric(ext)
        for form, coefficient in batch.image.vector_transport(ext, branch).items():
            er, ei = batch.image.gaussian(scale * coefficient)
            forms[batch.FORMS[form]].append((indices[paired], er, ei))
    return forms


def projected_w_difference(inverse_action, forms, beta_range):
    w = json.loads(batch.W.read_text())
    rows = w["highest_covectors"]["16"]["covector_rows"]
    assert len(rows) == 4
    answer = defaultdict(lambda: [0, 0])
    for sign, covector in ((1, rows[0]), (-1, rows[2])):
        for flat, wr, wi in covector:
            a, alpha = divmod(flat, 32)
            for beta in beta_range:
                for form, ar, ai in inverse_action[a, alpha, beta]:
                    for ext, er, ei in forms.get(form, ()):
                        qr, qi = wr * ar - wi * ai, wr * ai + wi * ar
                        value = answer[beta, ext]
                        value[0] += sign * (er * qr - ei * qi)
                        value[1] += sign * (er * qi + ei * qr)
    return {key: tuple(value) for key, value in answer.items() if any(value)}


def query(masks, mode, typ, branch, inverse_action, spinor, inverse_spinor, paction):
    forms = form_adapter(typ, branch)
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
                    orientation = (-1 if (smask & ((1 << slot) - 1)).bit_count() & 1 else 1)
                    for form, ar, ai in inverse_action[a, alpha, beta]:
                        cr = sign * orientation * psign * (wr * ar - wi * ai)
                        ci = sign * orientation * psign * (wr * ai + wi * ar)
                        if cr or ci:
                            add(physical[smask, form], rowid, cr, ci)
    result = defaultdict(lambda: defaultdict(dict))
    source_degree = 5 if mode == "momentum" else 5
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
                add(result[ext][radical, active], rowid, qr, qi)
    return result


def evaluate(query_rows, typ, source_basis, target_rows):
    operators, _ = extops.basis(typ)
    lookup = defaultdict(list)
    for copy, vector in enumerate(source_basis):
        for radical, active, coefficient in vector:
            lookup[tuple(radical), tuple(active)].append((copy, q(coefficient)
                                                            if isinstance(coefficient, list)
                                                            else Fraction(coefficient)))
    values = [[[Fraction(0), Fraction(0)] for _ in range(target_rows)]
              for _ in source_basis]
    for ext, by_key in query_rows.items():
        for key, rows in by_key.items():
            for path, opfactor in operators[ext].items():
                for prior, orientation in momentum.adjoint_word(key, path).items():
                    for copy, coefficient in lookup.get(prior, ()):
                        factor = opfactor * orientation * coefficient
                        for rowid, (re, im) in rows.items():
                            values[copy][rowid][0] += factor * re
                            values[copy][rowid][1] += factor * im
    return values


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--pivot-count", type=int, default=1)
    args = parser.parse_args()
    assert 1 <= args.pivot_count <= 18
    spinor, inverse_spinor = source_maps()
    masks, pair_path = target_masks(spinor, args.pivot_count)
    target_count = len(masks)
    _, inverse_action = batch.probe.actions()
    prepath = BASE / "theta12_lift_preflight.json"
    pre = json.loads(prepath.read_text())
    paction = {rho: (beta, psign) for beta, rho, psign in pre["momentum_active_spinor_entries"]}
    assert len(paction) == 16
    structural = {}
    for typ, branch in BRANCHES:
        forms = form_adapter(typ, branch)
        radical = projected_w_difference(inverse_action, forms, range(16))
        active = projected_w_difference(inverse_action, forms, range(16, 32))
        assert not radical
        structural[branch] = {"k6_radical_action_nonzero": len(radical),
                              "k5_active_action_nonzero": len(active)}
    assert [structural[b]["k5_active_action_nonzero"]
            for _, b in BRANCHES] == [0, 0, 26, 0]
    correction_path = BASE / "theta12_source_highest_fast_k5_84.json"
    if not correction_path.exists():
        correction_path = BASE / "theta12_source_highest_k5_84.json"
    correction = json.loads(correction_path.read_text())
    assert correction["multiplicity"] == 47
    qcorr = query(masks, "d0", "84", "84n", inverse_action,
                  spinor, inverse_spinor, paction)
    correction_values = evaluate(qcorr, "84", correction["basis"], target_count)
    # Two independent j3 scalar witnesses are columns 6 and 7 of the exact 46D basis.
    j3path = BASE / "theta10_j3_scalar_46d_v1.json"
    j3 = json.loads(j3path.read_text())
    labels_path = BASE / "theta10_j0123_lift_relation_basis.json"
    labels = [tuple(label) for label in json.loads(labels_path.read_text())["source_labels"]]
    leading = [{i: q(value) for i, value in j3["leading_source_vectors"][column]}
               for column in (6, 7)]
    momentum_values = [[[Fraction(0), Fraction(0)] for _ in range(target_count)] for _ in range(2)]
    source_paths = []
    query_counts = {}
    for typ, branch in BRANCHES:
        path = BASE / f"theta10_source_highest_fast_k5_{typ}.json"
        if not path.exists():
            path = BASE / f"theta10_source_highest_k5_{typ}.json"
        source_paths.append(path)
        source = json.loads(path.read_text())
        vectors = []
        for witness in leading:
            combined = defaultdict(Fraction)
            for index, weight in witness.items():
                k, label, b, copy = labels[index]
                if (k, label, b) != (5, typ, branch):
                    continue
                for radical, active, coefficient in source["basis"][copy]:
                    combined[tuple(radical), tuple(active)] += weight * coefficient
            vectors.append([[list(radical), list(active), coefficient]
                            for (radical, active), coefficient in combined.items()
                            if coefficient])
        qm = query(masks, "momentum", typ, branch, inverse_action,
                   spinor, inverse_spinor, paction)
        query_counts[branch] = sum(len(rows) for rows in qm.values())
        values = evaluate(qm, typ, vectors, target_count)
        for witness in range(2):
            for row in range(target_count):
                for component in range(2):
                    momentum_values[witness][row][component] += values[witness][row][component]
    correction_real = [[correction_values[copy][row][part]
                        for copy in range(47)] for row in range(target_count) for part in range(2)]
    leading_real = [[momentum_values[copy][row][part]
                     for copy in range(2)] for row in range(target_count) for part in range(2)]
    rank, _, _ = row_rank(
        [[correction_real[row][col] for row in range(2 * target_count)]
         for col in range(47)])
    joined_rank, _, _ = row_rank(
        [[correction_real[row][col] for row in range(2 * target_count)] for col in range(47)] +
        [[leading_real[row][col] for row in range(2 * target_count)] for col in range(2)]
    )
    inputs = [pair_path, prepath, correction_path, j3path, labels_path,
              batch.W, batch.PHASE, *source_paths]
    report = {
        "schema": ("direct-splitting-fourform330-theta12-j5-guided-seven-rows-v1"
                   if args.pivot_count == 1 else
                   "direct-splitting-fourform330-theta12-j5-guided-expanded-rows-v1"),
        "passed": True,
        "target_masks": masks,
        "target_w320_covector_difference": "highest16 copy0 minus copy2",
        "structural_projected_action": structural,
        "k6_all_source_weight_annihilation": True,
        "k5_correction_columns": 47,
        "k5_correction_84n_rational_pairs": [
            [[pair(v) for v in row] for row in column] for column in correction_values
        ],
        "leading_witness_source_columns": [6, 7],
        "leading_momentum_rational_pairs": [
            [[pair(v) for v in row] for row in witness] for witness in momentum_values
        ],
        ("correction_rank_on_14_real_rows" if args.pivot_count == 1
         else "correction_rank_on_selected_real_rows"): rank,
        "augmented_with_two_leading_momentum_rank": joined_rank,
        "query_key_counts": query_counts,
        "bindings": {str(path.relative_to(ROOT)): digest(path) for path in inputs},
        "boundary": ("Seven physical j5 rows, not a complete invariant target. "
                     if args.pivot_count == 1 else
                     f"{target_count} physical j5 rows, not a complete invariant target. ") +
                    "k6 annihilation holds before highest projection for all four source branches. The lower j0..4 correction constraints are relaxed; rank equality here is only a necessary screen. No full first-lift or all-leading conclusion.",
    }
    out = BASE / ("theta12_j5_guided_seven_rows_v1.json" if args.pivot_count == 1
                  else f"theta12_j5_guided_p{args.pivot_count}_v1.json")
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(out.relative_to(ROOT)),
                      "sha256": digest(out), "correction_rank": rank,
                      "augmented_rank": joined_rank,
                      "structural": structural}), flush=True)


if __name__ == "__main__":
    main()
