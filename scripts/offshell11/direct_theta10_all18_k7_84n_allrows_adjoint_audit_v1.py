#!/usr/bin/env python3
"""Separate physical-query/adjoint replay of three new j7 source blocks."""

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
import direct_theta12_missing159_copy0_forward_canary_v1 as physical
import direct_theta10_all18_k7_84n_forward_canary_v1 as momentum


def q(value):
    return Fraction(*value) if isinstance(value, list) else Fraction(value)


def pair(value):
    return [value.numerator, value.denominator]


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    assert shutil.disk_usage(ROOT).free >= 15 * 2**30
    relation_path = BASE / 'theta10_j0123_lift_relation_basis.json'
    highest_path = BASE / 'theta10_source_highest_k7_84.json'
    response_path = BASE / 'theta12_all18_complete_source_response_v1.json'
    pre_path = BASE / 'theta12_lift_preflight.json'
    relation = json.loads(relation_path.read_text())
    highest = json.loads(highest_path.read_text())
    response = json.loads(response_path.read_text())
    pre = json.loads(pre_path.read_text())
    assert all(item['passed'] for item in (relation, highest, response, pre))
    spinor, inverse_spinor = old.source_maps()
    _, inverse_action = batch.probe.actions()
    covectors = json.loads(batch.W.read_text())['highest_covectors']
    covectors = {typ: table['covector_rows'] for typ, table in covectors.items()}
    paction = {rho: (beta, sign)
               for beta, rho, sign in pre['momentum_active_spinor_entries']}
    target = full.targets(7, spinor)
    forms = defaultdict(list)
    for ext, entries in enumerate(physical.physical_form_rows('84', '84n')):
        for form, re, im in entries:
            forms[form].append((ext, re, im))
    query = defaultdict(lambda: defaultdict(dict))
    masks = 0
    for row, item in enumerate(target):
        cells = momentum.momentum_query(item, inverse_action, covectors, paction)
        for (mask, form), weight in cells.items():
            radical = tuple(sorted(inverse_spinor[beta][1]
                                   for beta in range(32)
                                   if mask >> beta & 1 and inverse_spinor[beta][0] == 0))
            active = tuple(sorted(inverse_spinor[beta][1]
                                  for beta in range(32)
                                  if mask >> beta & 1 and inverse_spinor[beta][0] == 1))
            if len(radical) != 7:
                continue
            assert len(active) == 3
            check, phase = batch.pair.mapped_mask(radical, active, spinor)
            assert check == mask
            masks += 1
            for ext, er, ei in forms.get(form, ()):
                re, im = physical.multiply(phase, (er, ei))
                re, im = physical.multiply((re, im), weight)
                if re or im:
                    prior = query[ext][radical, active].get(row, (0, 0))
                    query[ext][radical, active][row] = (prior[0] + re, prior[1] + im)
    labels = (34, 35, 36)
    source_coefficients = {}
    for free in labels:
        weights = momentum.source_weights(relation, free)
        assert all((degree, typ, branch) == (7, '84', '84n')
                   for degree, typ, branch, copy in weights)
        combined = defaultdict(Fraction)
        for (_, _, _, copy), scale in weights.items():
            for radical, active, value in highest['basis'][copy]:
                combined[tuple(radical), tuple(active)] += scale * q(value)
        source_coefficients[free] = {key: value for key, value in combined.items()
                                     if value}
    values = {free: [[Fraction(0), Fraction(0)] for _ in target]
              for free in labels}
    operators, _ = old.extops.basis('84')
    matched_words = 0
    for ext, by_key in query.items():
        for key, target_rows in by_key.items():
            for path, external_scale in operators[ext].items():
                for prior, orientation in old.momentum.adjoint_word(key, path).items():
                    weights = [(free, coefficients.get(prior))
                               for free, coefficients in source_coefficients.items()]
                    weights = [(free, value) for free, value in weights if value]
                    if not weights:
                        continue
                    matched_words += 1
                    for free, weight in weights:
                        scale = external_scale * orientation * weight
                        for row, (re, im) in target_rows.items():
                            values[free][row][0] += scale * re
                            values[free][row][1] += scale * im
    checks = 0
    for free in labels:
        archived = [q(value) for value
                    in response['new_k7_84n_j7_rows'][str(free)]]
        assert len(archived) == 356
        for row, (re, im) in enumerate(values[free]):
            assert re == archived[2 * row] and im == archived[2 * row + 1]
            checks += 2
    receipt = {'schema': 'strict330-all18-new-k7-84n-allrows-physical-adjoint-v1',
               'passed': True, 'source_labels': list(labels),
               'target_complex_rows': len(target),
               'exact_real_imag_checks': checks,
               'physical_source_mask_form_visits': masks,
               'matched_abstract_adjoint_words': matched_words,
               'combined_highest_supports': {str(free): len(entries)
                                             for free, entries in source_coefficients.items()},
               'scope': 'Separate original physical gamma/Hodge/R-J momentum query and exact highest-adjoint contraction reproduces all 1068 real/imag j7 entries for the three newly added weighted k7/84n source lines. Original-forward one-row transport controls are separate. The older source-specific correction terms have radical degree at most four and cannot reach j7.',
               'bindings': {str(path.relative_to(ROOT)): digest(path)
                            for path in (relation_path, highest_path,
                                         response_path, pre_path, batch.W,
                                         batch.PHASE, batch.probe.ACTIONS,
                                         Path(__file__))}}
    output = BASE / 'theta12_all18_new_k7_84n_allrows_adjoint_audit_v1.json'
    assert not output.exists()
    output.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(output.relative_to(ROOT), digest(output), checks, flush=True)


if __name__ == '__main__':
    main()
