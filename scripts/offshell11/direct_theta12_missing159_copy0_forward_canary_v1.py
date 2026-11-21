#!/usr/bin/env python3
"""Original-forward physical ABI canaries for the omitted theta12 corrections."""

import argparse
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import itertools
import json
from pathlib import Path
import shutil
import sys

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch
import direct_splitting_fourform330_d1_320_theta12_six_full_j7_j10_mod_v1 as full


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def q(value):
    return Fraction(*value) if isinstance(value, list) else Fraction(value)


def pair(value):
    return [value.numerator, value.denominator]


def physical_form_rows(typ, branch):
    degree = {'36': 2, '84': 3, '126': 4}[typ]
    exts = list(itertools.combinations(range(9), degree))
    lookup = {ext: index for index, ext in enumerate(exts)}
    result = [None] * len(exts)
    for ext in exts:
        paired, metric = batch.image.inverse_form_metric(ext)
        index = lookup[paired]
        assert result[index] is None
        result[index] = [(batch.FORMS[form],
                          *batch.image.gaussian(metric * value))
                         for form, value in batch.image.vector_transport(ext, branch).items()]
    assert all(row is not None for row in result)
    return result


def one_target_query(item, inverse_action, covectors):
    by_mask = defaultdict(lambda: defaultdict(lambda: [0, 0]))
    tmask = item['physical_mask']
    for copy, sign in item['w_covectors']:
        for flat, wr, wi in covectors[item['target_type']][copy]:
            a, alpha = divmod(flat, 32)
            for beta in range(32):
                if tmask >> beta & 1:
                    continue
                smask = tmask | (1 << beta)
                orientation = -1 if (smask & ((1 << beta) - 1)).bit_count() & 1 else 1
                for form, ar, ai in inverse_action[a, alpha, beta]:
                    re = sign * orientation * (wr * ar - wi * ai)
                    im = sign * orientation * (wr * ai + wi * ar)
                    if re or im:
                        value = by_mask[smask][form]
                        value[0] += re
                        value[1] += im
    return {mask: {form: tuple(value) for form, value in forms.items()
                   if value[0] or value[1]}
            for mask, forms in by_mask.items()
            if any(value[0] or value[1] for value in forms.values())}


def multiply(left, right):
    return (left[0] * right[0] - left[1] * right[1],
            left[0] * right[1] + left[1] * right[0])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--type', choices=('84', '36', '126'), required=True)
    args = parser.parse_args()
    assert shutil.disk_usage(ROOT).free >= 15 * 2**30
    typ = args.type
    source_degree = 7 if typ == '84' else 8
    original_degree = 12 - source_degree
    highest_path = BASE / f'theta12_source_highest_fast_k{original_degree}_{typ}.json'
    saved_path = BASE / 'theta12_six_full_relaxed_complete_mod_v1.json'
    highest = json.loads(highest_path.read_text())
    saved = json.loads(saved_path.read_text())
    assert highest['passed'] and saved['passed']
    # The saved omitted-family columns choose the unsigned tuple-swap basis.
    # For k7 this is minus the canonical exterior-factor swap, uniformly
    # across every copy and every target grade.
    sign = 1
    seed = [[active, radical, sign * q(value)]
            for radical, active, value in highest['basis'][0]]
    summary, lowered = batch.lowering.transport(typ, [
        {'radical_degree': source_degree, 'copy': 0, 'seed': seed}])
    phase_path = batch.PHASE
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, _ = batch.scalar.frame()
    spinor = batch.image.spinor_maps(g, c, phase, batch.cd.charge_dual())
    target_indices = [(7, 0)] if typ == '84' else [(7, 0), (8, 12 if typ == '36' else 13)]
    targets = {(grade, index): full.targets(grade, spinor)[index]
               for grade, index in target_indices}
    _, inverse_action = batch.probe.actions()
    covectors = json.loads(batch.W.read_text())['highest_covectors']
    covectors = {typ: table['covector_rows'] for typ, table in covectors.items()}
    queries = {key: one_target_query(target, inverse_action, covectors)
               for key, target in targets.items()}
    branches = ('84p', '84n') if typ == '84' else (typ,)
    form_rows = {branch: physical_form_rows(typ, branch) for branch in branches}
    totals = {branch: {key: [Fraction(0), Fraction(0)] for key in target_indices}
              for branch in branches}
    hits = {branch: {key: 0 for key in target_indices} for branch in branches}
    mutation = None
    records = 0
    for external, rows in enumerate(lowered):
        for radical, active, numerator, denominator in rows[0]:
            records += 1
            mask, spin_phase = batch.pair.mapped_mask(radical, active, spinor)
            for key, query in queries.items():
                matched = query.get(mask)
                if not matched:
                    continue
                for branch in branches:
                    for form, fr, fi in form_rows[branch][external]:
                        action = matched.get(form)
                        if action is None:
                            continue
                        re, im = multiply(spin_phase, (fr, fi))
                        re, im = multiply((re, im), action)
                        value = (Fraction(numerator * re, denominator),
                                 Fraction(numerator * im, denominator))
                        totals[branch][key][0] += value[0]
                        totals[branch][key][1] += value[1]
                        hits[branch][key] += 1
                        if mutation is None and (value[0] or value[1]):
                            mutation = {'branch': branch, 'target': list(key),
                                        'external': external,
                                        'source_record': [radical, active, numerator, denominator],
                                        'doubling_delta': [pair(value[0]), pair(value[1])]}
    assert records == summary['support_by_copy'][0]
    assert mutation is not None
    checked = {}
    for branch in branches:
        label = [source_degree, typ, branch, 0]
        index = saved['new_missing_labels'].index(label)
        column = saved['new_missing_columns'][index]
        for key in target_indices:
            grade, target_index = key
            offset = 428 if grade == 7 else 784
            expected = [q(column[offset + 2 * target_index]),
                        q(column[offset + 2 * target_index + 1])]
            actual = totals[branch][key]
            assert actual == expected, (branch, key, actual, expected)
            checked[f'{branch}/j{grade}/row{target_index}'] = {
                'value': [pair(x) for x in actual], 'hits': hits[branch][key]}
    report = {'schema': 'strict330-missing159-original-forward-copy0-v1',
              'passed': True, 'type': typ, 'source_degree': source_degree,
              'source_highest_copy': 0, 'highest_seed_terms': len(seed),
              'physical_transport_records': records,
              'selected_target_queries': {str(key): len(query)
                                          for key, query in queries.items()},
              'checked': checked, 'positive_one_record_doubling_mutation': mutation,
              'scope': 'Original highest lowering, Hodge-paired external transport, R-J spinor transport, and forward projected gamma action on one nonzero selected j7/j8 target coordinate per branch. This is an ABI canary, not a full 159-column original-forward replay.',
              'bindings': {str(path.relative_to(ROOT)): digest(path)
                           for path in (highest_path, saved_path, batch.W,
                                        phase_path, batch.probe.ACTIONS,
                                        Path(__file__))}}
    output = BASE / f'theta12_six_missing159_{typ}_copy0_forward_canary_v1.json'
    assert not output.exists()
    output.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(output.relative_to(ROOT), digest(output), checked, flush=True)


if __name__ == '__main__':
    main()
