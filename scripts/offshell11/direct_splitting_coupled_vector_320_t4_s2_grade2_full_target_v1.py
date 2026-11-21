#!/usr/bin/env python3
"""Full unselected grade-two image and defect comparison for the correction."""

import gzip
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from fractions import Fraction
from math import lcm
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s4_mixed_full_replay_v1 as source_ops
import direct_splitting_coupled_vector_320_t4_s4_selected_defect_v1 as prior
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
SOLUTION = BASE / 'coupled_vector_320_t4_s2_on_s1_channel_screen_v1.json'
DELTA = BASE / 'coupled_vector_320_t4_s2_grade4_holdout_joint_79_exact_v1.json'
FIT = BASE / 'coupled_vector_320_t4_s2_joint_grade45_incremental_95f666cd014a_v2_exact_v2.json'
DEFECT = BASE / 'coupled_vector_320_t4_s2_grade2_full_target_defect_v1.json'
SELECTED_GATE = BASE / 'coupled_vector_320_t4_s2_grade2_full_selected_v1.json'
OUT = BASE / 'coupled_vector_320_t4_s2_grade2_full_target_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def image(source, actions, output):
    forward = 0
    for (ext, mask), pair in source.items():
        remaining = mask
        while remaining:
            bit = remaining & -remaining
            beta = bit.bit_length() - 1
            remaining ^= bit
            target = mask ^ bit
            if (target & 0xffff).bit_count() != 2:
                continue
            orientation = -1 if (mask & (bit - 1)).bit_count() & 1 else 1
            for a, alpha, action in actions[ext][beta]:
                forward += 1
                re, im = prior.mul(pair, action)
                slot = output[a, alpha, target]
                slot[0] += orientation * re
                slot[1] += orientation * im
    return forward


def main():
    assert not OUT.exists()
    solution = json.loads(SOLUTION.read_text())
    delta = json.loads(DELTA.read_text())
    fit = json.loads(FIT.read_text())
    defect = json.loads(DEFECT.read_text())
    selected_gate = json.loads(SELECTED_GATE.read_text())
    assert all(item['passed'] for item in (solution, delta, fit, defect,
                                         selected_gate))
    assert fit['mode'] == 'exact_fit' and fit['exact_zero']
    assert defect['nonzero_target_keys'] == 2355840
    assert selected_gate['exact_zero']
    coefficients = defaultdict(Fraction)
    base_common = solution['common_integer_multiplier']
    for term in solution['nonzero_terms']:
        coefficients[term['label']] += Fraction(*term['coefficient'])
    for term in delta['terms']:
        coefficients[term['label']] += Fraction(*term['coefficient']) / base_common
    assert not any(term['label'].startswith(('old_k2_', 'old_k3_'))
                   for term in fit['terms'])
    coefficients = {label: value for label, value in coefficients.items()
                    if label.startswith(('old_k2_', 'old_k3_')) and value}
    assert {label for label in coefficients if label.startswith('old_k2_')} == {
        f'old_k2_84p_copy{i}' for i in range(13)}
    common = lcm(*(value.denominator for value in coefficients.values()))
    bindings = {Path(__file__), SOLUTION, DELTA, FIT, DEFECT,
                SELECTED_GATE,
                Path(source_ops.__file__), Path(prior.__file__),
                Path(old.__file__), Path(lowering.__file__),
                Path(sextic.__file__), Path(scalar.__file__), Path(cd.__file__)}
    payload = ROOT / defect['payload']
    assert sha(payload) == defect['payload_sha256']
    bindings.add(payload)
    with gzip.open(payload, 'rt') as handle:
        rows = json.load(handle)['rows']
    baseline = {tuple(row[:3]): tuple(row[3:]) for row in rows}
    assert len(baseline) == 2355840
    assert all((mask & 0xffff).bit_count() == 2 for _, _, mask in baseline)
    phase_path = ROOT / 'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    bindings.add(phase_path)
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
    dual = [c @ x @ (-c) for x in gamma]
    projected = sextic.projected_actions(gamma, c, metric, dual)
    actions = {ext: [[(a, alpha, old.gaussian(value))
                      for a, alpha, value in row] for row in action_rows]
               for ext, action_rows in projected.items()}
    output = defaultdict(lambda: [0, 0])
    stats = []
    seen = set()
    for k, branch, groups in (
        (2, '84p', ((0, 13),)),
        (3, '36', ((0, 15),)),
        (3, '126', ((0, 5), (5, 10), (10, 15), (15, 20), (20, 23))),
    ):
        family = '84' if branch.startswith('84') else branch
        for start, stop in groups:
            path = BASE / (f'coupled_vector_320_t4_s0_old_transport_k{k}_'
                           f'{family}_{start}_{stop}_v1.json')
            receipt = json.loads(path.read_text())
            assert receipt['passed'] and receipt['copies'] == list(range(start, stop))
            selected = []
            for index, copy in enumerate(receipt['copies']):
                label = f'old_k{k}_{branch}_copy{copy}'
                if label in coefficients:
                    assert label not in seen
                    seen.add(label)
                    selected.append((index, int(common * coefficients[label])))
            if not selected:
                continue
            record_path = ROOT / receipt['payload']
            assert sha(record_path) == receipt['payload_sha256']
            bindings.update((path, record_path))
            with gzip.open(record_path, 'rt') as handle:
                records = json.load(handle)['rows']
            records = source_ops.combine(records, selected)
            exts = list(itertools.combinations(range(9), lowering.LENGTHS[family]))
            transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
            source, bound = source_ops.exact_source_column(
                records, exts, transformed, spinor)
            assert all((mask & 0xffff).bit_count() == k for _, mask in source)
            forward = image(source, actions, output)
            stats.append({'k': k, 'branch': branch, 'copies': [start, stop],
                          'terms': len(selected), 'source_keys': len(source),
                          'source_bound': bound, 'forward_records': forward,
                          'target_keys_total': len(output)})
            print('GROUP', k, branch, start, stop, len(source), len(output),
                  flush=True)
            del source, records
    assert seen == set(coefficients)
    correction_keys_visited = len(output)
    off_original_support_visited = sum(key not in baseline for key in output)
    selected_keys_visited = sum(sextic.selected(*key) for key in output)
    assert selected_keys_visited == selected_gate['selected_keys_visited_by_correction']
    for key, pair in baseline.items():
        slot = output[key]
        slot[0] += common * pair[0]
        slot[1] += common * pair[1]
    nonzero_count = selected_nonzero_count = 0
    first_nonzero = []
    for key, pair in output.items():
        if not any(pair):
            continue
        nonzero_count += 1
        selected_nonzero_count += sextic.selected(*key)
        if len(first_nonzero) < 8:
            first_nonzero.append([*key, *pair])
    assert selected_nonzero_count == 0
    report = {
        'schema': 'coupled-vector-320-t4-s2-grade2-full-target-v1',
        'passed': True, 'exact_zero': nonzero_count == 0,
        'integer_source_multiplier': common,
        'original_nonzero_keys': len(baseline),
        'target_keys_visited_by_correction': correction_keys_visited,
        'target_keys_in_union': len(output),
        'off_original_support_visited': off_original_support_visited,
        'selected_keys_visited_by_correction': selected_keys_visited,
        'selected_nonzero_residual_keys': selected_nonzero_count,
        'nonzero_keys': nonzero_count, 'first_nonzero': first_nonzero,
        'groups': stats,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': ('Complete unselected grade-two image of the fixed k2/k3 '
                     'correction compared with the complete full-target '
                     'grade-two defect. K5/k6 cannot reach this grade. This '
                     'does not cover grades three through five or source and '
                     'physical conditions.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'exact_zero': nonzero_count == 0,
                      'nonzero_keys': nonzero_count,
                      'target_keys_visited': len(output)}), flush=True)


if __name__ == '__main__':
    main()
