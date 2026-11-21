#!/usr/bin/env python3
"""Reassemble all omitted theta12 columns from physical queries and exact highest seeds."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import shutil
import sys

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch
import direct_splitting_fourform330_d1_320_theta12_j5_guided_rows as old
import direct_splitting_fourform330_d1_320_theta12_six_full_j7_j10_mod_v1 as full
import direct_theta12_missing159_copy0_forward_canary_v1 as forward


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def pair(value):
    return [value.numerator, value.denominator]


def q(value):
    return Fraction(*value) if isinstance(value, list) else Fraction(value)


def make_query(targets, degree, typ, branch, spinor, inverse_spinor,
               inverse_action, covectors):
    by_form = defaultdict(list)
    for ext, row in enumerate(forward.physical_form_rows(typ, branch)):
        for form, re, im in row:
            by_form[form].append((ext, re, im))
    query = defaultdict(lambda: defaultdict(dict))
    source_masks = 0
    for rowid, target in enumerate(targets):
        physical = forward.one_target_query(target, inverse_action, covectors)
        for mask, forms in physical.items():
            radical = tuple(sorted(inverse_spinor[beta][1]
                                   for beta in range(32)
                                   if mask >> beta & 1 and inverse_spinor[beta][0] == 0))
            if len(radical) != degree:
                continue
            active = tuple(sorted(inverse_spinor[beta][1]
                                  for beta in range(32)
                                  if mask >> beta & 1 and inverse_spinor[beta][0] == 1))
            check, phase = batch.pair.mapped_mask(radical, active, spinor)
            assert check == mask and len(active) == 12 - degree
            source_masks += 1
            for form, physical_weight in forms.items():
                for ext, er, ei in by_form.get(form, ()):
                    re, im = forward.multiply(phase, (er, ei))
                    re, im = forward.multiply((re, im), physical_weight)
                    if re or im:
                        current = query[ext][radical, active].get(rowid, (0, 0))
                        query[ext][radical, active][rowid] = (current[0] + re,
                                                              current[1] + im)
    return query, source_masks


def evaluate(query, typ, basis, degree, target_count):
    operators, _ = old.extops.basis(typ)
    # Match the saved free correction coordinates: unsigned tuple swap.
    # The canonical signed swap differs by one global minus on k7 columns.
    sign = 1
    lookup = defaultdict(list)
    for copy, vector in enumerate(basis):
        for radical, active, coefficient in vector:
            lookup[tuple(active), tuple(radical)].append((copy, sign * q(coefficient)))
    out = [[[Fraction(0), Fraction(0)] for _ in range(target_count)]
           for _ in basis]
    words = 0
    for ext, by_key in query.items():
        for key, target_rows in by_key.items():
            for path, external_weight in operators[ext].items():
                for prior, orientation in old.momentum.adjoint_word(key, path).items():
                    matches = lookup.get(prior)
                    if not matches:
                        continue
                    words += 1
                    for copy, coefficient in matches:
                        scale = external_weight * orientation * coefficient
                        for row, (re, im) in target_rows.items():
                            out[copy][row][0] += scale * re
                            out[copy][row][1] += scale * im
    return out, words


def main():
    assert shutil.disk_usage(ROOT).free >= 15 * 2**30
    saved_path = BASE / 'theta12_six_full_relaxed_complete_mod_v1.json'
    saved = json.loads(saved_path.read_text())
    assert saved['passed']
    spinor, inverse_spinor = old.source_maps()
    _, inverse_action = batch.probe.actions()
    covectors = json.loads(batch.W.read_text())['highest_covectors']
    covectors = {typ: row['covector_rows'] for typ, row in covectors.items()}
    checks = {}
    bindings = {str(saved_path.relative_to(ROOT)): digest(saved_path),
                str(batch.W.relative_to(ROOT)): digest(batch.W),
                str(batch.probe.ACTIONS.relative_to(ROOT)): digest(batch.probe.ACTIONS)}
    total_coefficients = 0
    for degree, typ, branch in ((7, '84', '84p'), (7, '84', '84n'),
                                (8, '36', '36'), (8, '126', '126')):
        highest_path = BASE / f'theta12_source_highest_fast_k{12-degree}_{typ}.json'
        highest = json.loads(highest_path.read_text())
        assert highest['passed']
        bindings[str(highest_path.relative_to(ROOT))] = digest(highest_path)
        copied = 0
        source_masks = 0
        words = 0
        for grade in (7, 8):
            if degree not in (grade, grade + 1):
                continue
            targets = full.targets(grade, spinor)
            query, masks = make_query(targets, degree, typ, branch, spinor,
                                      inverse_spinor, inverse_action, covectors)
            values, count = evaluate(query, typ, highest['basis'], degree, len(targets))
            source_masks += masks
            words += count
            offset = 428 if grade == 7 else 784
            for copy, row in enumerate(values):
                label = [degree, typ, branch, copy]
                index = saved['new_missing_labels'].index(label)
                archived = saved['new_missing_columns'][index]
                for target, (re, im) in enumerate(row):
                    assert re == q(archived[offset + 2 * target]), (label, grade, target, re)
                    assert im == q(archived[offset + 2 * target + 1]), (label, grade, target, im)
                    total_coefficients += 2
                copied += 1
        checks[f'k{degree}/{branch}'] = {
            'source_copies': len(highest['basis']),
            'target_grades': [grade for grade in (7, 8)
                              if degree in (grade, grade + 1)],
            'copy_grade_checks': copied, 'source_mask_visits': source_masks,
            'matched_adjoint_words': words}
        print('CHECKED', degree, branch, checks[f'k{degree}/{branch}'], flush=True)
    assert sum(row['source_copies'] for row in checks.values()) == 159
    receipt = {'schema': 'strict330-missing159-allcopy-adjoint-physical-audit-v1',
               'passed': True, 'columns': 159,
               'exact_real_imag_coefficient_checks': total_coefficients,
               'branch_checks': checks,
               'scope': 'Every saved omitted theta12 k7/84p,84n and k8/36,126 correction coefficient on full invariant j7/j8 target is reconstructed from a separate physical gamma/Hodge/R-J target query and exact highest adjoint contraction. Copy0 original-forward physical canaries are separate. This is not an original-forward replay of all 159 copies and does not impose earlier target equations.',
               'bindings': {**bindings,
                            str(Path(__file__).relative_to(ROOT)): digest(Path(__file__))}}
    output = BASE / 'theta12_six_missing159_allcopy_adjoint_audit_v1.json'
    assert not output.exists()
    output.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(output.relative_to(ROOT), digest(output), flush=True)


if __name__ == '__main__':
    main()
