#!/usr/bin/env python3
"""Complete 1172-row first-lift responses of the 18 saved source lines."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import shutil
import sys

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta12_six_full_j7_j10_mod_v1 as full
import direct_splitting_fourform330_d1_320_theta12_j6_full89_copy_response as action
import direct_splitting_fourform330_d1_320_theta12_j5_guided_rows as old
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch


def read(name):
    path = BASE / name
    entry = json.loads(path.read_text())
    assert entry['passed'], name
    return entry


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def q(value):
    return Fraction(*value) if isinstance(value, list) else Fraction(value)


def pair(value):
    return [value.numerator, value.denominator]


def rank(rows):
    work = [row[:] for row in rows]
    pivot = 0
    for column in range(len(work[0])):
        chosen = next((row for row in range(pivot, len(work))
                       if work[row][column]), None)
        if chosen is None:
            continue
        work[pivot], work[chosen] = work[chosen], work[pivot]
        scale = work[pivot][column]
        work[pivot] = [value / scale for value in work[pivot]]
        for row in range(len(work)):
            if row != pivot and work[row][column]:
                scale = work[row][column]
                work[row] = [value - scale * other
                             for value, other in zip(work[row], work[pivot])]
        pivot += 1
        if pivot == len(work):
            break
    return pivot


def main():
    assert shutil.disk_usage(ROOT).free >= 15 * 2**30
    selected = read('theta12_j6_j8_whole38_exact_selected_kernel_v1.json')
    low = read('theta12_j6_j8_whole38_joint_matrix_v1.json')
    six = read('theta12_six_full_j7_j8_append_checkpoint_v1.json')
    high = read('theta10_six_highgrade_momentum_v1.json')
    relation = read('theta10_j0123_lift_relation_basis.json')
    pre = read('theta12_lift_preflight.json')
    quotient = read('theta12_six_full_relaxed_exact_quotient_v1.json')
    labels = selected['free_source_labels']
    assert labels == [0, 1, 2, 7, 8, 9, 14, 15, 16, 34, 35, 36,
                      44, 45, 46, 47, 48, 49]
    spinor, inverse_spinor = old.source_maps()
    _, inverse_action = batch.probe.actions()
    paction = {rho: (beta, sign)
               for beta, rho, sign in pre['momentum_active_spinor_entries']}
    target = full.targets(7, spinor)
    query = action.query(target, '84', '84n', 'momentum', 7,
                         inverse_action, spinor, inverse_spinor, paction)
    basis = read('theta10_source_highest_k7_84.json')['basis']
    values = old.evaluate(query, '84', basis, len(target))
    new_j7 = {}
    source_weights = {}
    for label in (34, 35, 36):
        weights = full.source_weights(relation, label)
        assert all(degree <= 7 for degree, _, _, _ in weights)
        assert all((typ, branch) == ('84', '84n')
                   for degree, typ, branch, _ in weights if degree == 7)
        source_weights[label] = [[list(key), pair(value)]
                                 for key, value in sorted(weights.items())
                                 if key[0] == 7]
        response = [[Fraction(0), Fraction(0)] for _ in target]
        for (degree, typ, branch, copy), weight in weights.items():
            if degree != 7:
                continue
            for index, value in enumerate(values[copy]):
                response[index][0] += weight * value[0]
                response[index][1] += weight * value[1]
        new_j7[label] = [entry for row in response for entry in row]
    saved_six_middle = {label: [q(value) for value in row]
                        for label, row in zip(range(44, 50), six['six_append'])}
    low_map = {label: [q(value) for value in row]
               for label, row in zip(low['source_labels'], low['source_columns'])}
    complete = []
    for label in labels:
        if label <= 16:
            middle = [Fraction(0)] * 588
        elif label <= 36:
            middle = new_j7[label] + [Fraction(0)] * 232
        else:
            middle = saved_six_middle[label]
        upper = []
        if label < 44:
            upper = [Fraction(0)] * 156
        else:
            for grade in ('9', '10'):
                block = high['responses'][grade]
                sparse = {index: (q(re), q(im)) for index, re, im
                          in block['nonzero_by_free'][str(label)]}
                for index in range(block['targets']):
                    upper.extend(sparse.get(index, (Fraction(0), Fraction(0))))
        row = low_map[label] + middle + upper
        assert len(row) == 1172
        complete.append(row)
    saved = [[q(value) for value in row]
             for row in quotient['four_dual_source_responses']]
    duals = [{int(row): q(value) for row, value in entries}
             for entries in quotient['four_dual_sparse_rows']]
    responses = [[sum(weight * column[index] for index, weight in dual.items())
                  for column in complete] for dual in duals]
    assert [row[-6:] for row in responses] == saved
    scalars = [[q(value) for value in row]
               for row in selected['j7_j8_scalar_responses']]
    scalar_rows = [[scalars[column][index] for column in range(18)]
                   for index in range(4)]
    dual_rank = rank(responses)
    scalar_rank = rank(scalar_rows)
    augmented_rank = rank(responses + scalar_rows)
    receipt = {'schema': 'strict330-theta10-all18-complete-source-response-v1',
               'passed': True, 'source_labels': labels,
               'target_real_rows': 1172,
               'new_k7_84n_j7_source_weights': source_weights,
               'new_k7_84n_j7_rows': {str(label): [pair(value) for value in row]
                                      for label, row in new_j7.items()},
               'complete_source_columns': [[pair(value) for value in row]
                                           for row in complete],
               'four_existing_dual_responses': [[pair(value) for value in row]
                                                for row in responses],
               'four_scalar_rows': [[pair(value) for value in row]
                                    for row in scalar_rows],
               'ranks': {'existing_dual': dual_rank, 'scalar': scalar_rank,
                         'dual_plus_scalar': augmented_rank},
               'scope': 'Complete selected1172-row response on the 18 saved source-only selected-kernel representatives. The first nine have no radical degree above five; labels34..36 contribute only new j7/k7-84n momentum rows; labels44..49 match the prior complete six-line response. Older source-specific lower correction terms have radical degree at most four and cannot reach these target grades. This is a source response/old-four-dual screen, not yet an exact quotient by all513 corrections.',
               'bindings': {str((BASE / name).relative_to(ROOT)): digest(BASE / name)
                            for name in ('theta12_j6_j8_whole38_exact_selected_kernel_v1.json',
                                         'theta12_j6_j8_whole38_joint_matrix_v1.json',
                                         'theta12_six_full_j7_j8_append_checkpoint_v1.json',
                                         'theta10_six_highgrade_momentum_v1.json',
                                         'theta10_j0123_lift_relation_basis.json',
                                         'theta12_lift_preflight.json',
                                         'theta10_source_highest_k7_84.json',
                                         'theta12_six_full_relaxed_exact_quotient_v1.json')},
               'script_sha256': digest(Path(__file__))}
    path = BASE / 'theta12_all18_complete_source_response_v1.json'
    assert not path.exists()
    path.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(path.relative_to(ROOT), digest(path), receipt['ranks'], flush=True)


if __name__ == '__main__':
    main()
