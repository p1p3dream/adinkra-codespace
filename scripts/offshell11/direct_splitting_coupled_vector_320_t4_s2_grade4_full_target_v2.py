#!/usr/bin/env python3
"""Complete grade-four comparison with corrected incremental-fit normalization."""

import gzip
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from fractions import Fraction
from math import lcm
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s4_mixed_full_replay_v1 as source_ops
import direct_splitting_coupled_vector_320_t4_s4_selected_defect_v1 as prior
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
import p06_grade24_h3_type768_physical_source as adapter

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
SOLUTION = BASE / 'coupled_vector_320_t4_s2_on_s1_channel_screen_v1.json'
DELTA = BASE / 'coupled_vector_320_t4_s2_grade4_holdout_joint_79_exact_v1.json'
FIT = BASE / 'coupled_vector_320_t4_s2_joint_grade45_incremental_95f666cd014a_v2_exact_v2.json'
DEFECT = BASE / 'coupled_vector_320_t4_s2_grade4_full_target_defect_v1.json'
LOWER = BASE / 'coupled_vector_320_t4_s2_joint79_selected_grade5_full_v1.json'
FULL_GATE = BASE / 'coupled_vector_320_t4_s2_joint_grade45_fit_selected_grade4_full_gate_v1.json'
ZERO_GATE = BASE / 'coupled_vector_320_t4_s2_grade4_zero_rows_full_selected_v1.json'
K4_SCALAR = BASE / 'coupled_vector_320_theta10_highest_k4_scalar_v1.json'
VECTOR9_K5 = BASE / 'coupled_vector_320_theta10_vector_descent_k5_v1.json'
OUT = BASE / 'coupled_vector_320_t4_s2_grade4_full_target_v2.json'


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
            if (target & 0xffff).bit_count() != 4:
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
    lower = json.loads(LOWER.read_text())
    gate = json.loads(FULL_GATE.read_text())
    zero_gate = json.loads(ZERO_GATE.read_text())
    assert all(x['passed'] for x in (solution, delta, fit, defect, lower, gate,
                                   zero_gate))
    assert fit['mode'] == 'exact_fit' and fit['exact_zero']
    assert gate['exact_zero'] and gate['target_keys'] == 357058
    assert lower['holdout_keys'] == 357685
    lower_common = lower['integer_source_multiplier']
    assert zero_gate['exact_zero']
    assert defect['selected_nonzero_crosscheck_keys'] == 357058
    bindings = {Path(__file__), SOLUTION, DELTA, FIT, DEFECT, LOWER, FULL_GATE,
                ZERO_GATE,
                K4_SCALAR, VECTOR9_K5, Path(source_ops.__file__),
                Path(prior.__file__), Path(old.__file__),
                Path(lowering.__file__), Path(sextic.__file__),
                Path(jet.__file__), Path(scalar.__file__),
                Path(cd.__file__), Path(adapter.__file__)}
    payload = ROOT / defect['payload']
    assert sha(payload) == defect['payload_sha256']
    bindings.add(payload)
    with gzip.open(payload, 'rt') as handle:
        rows = json.load(handle)['rows']
    baseline = {tuple(row[:3]): tuple(row[3:]) for row in rows}
    assert len(baseline) == defect['nonzero_target_keys']
    assert all((mask & 0xffff).bit_count() == 4 for _, _, mask in baseline)
    del rows

    fixed = defaultdict(Fraction)
    base_common = solution['common_integer_multiplier']
    for term in solution['nonzero_terms']:
        fixed[term['label']] += Fraction(*term['coefficient'])
    for term in delta['terms']:
        fixed[term['label']] += Fraction(*term['coefficient']) / base_common
    assert lcm(*(value.denominator for value in fixed.values() if value)) == lower_common
    fixed = {label: value for label, value in fixed.items()
             if ('_k4_' in label or '_k5_' in label) and value}
    assert len(fixed) == 90
    descent = json.loads(VECTOR9_K5.read_text())
    assert descent['passed'] and descent['copies'] == 13
    descent_payload = ROOT / descent['payload']
    assert sha(descent_payload) == descent['payload_sha256']
    bindings.add(descent_payload)
    with gzip.open(descent_payload, 'rt') as handle:
        descent_rows = json.load(handle)['rows']
    descent_scale = {}
    for copy in range(13):
        value = 1
        for row in descent_rows:
            for item in row[copy]:
                value = lcm(value, item[3])
        descent_scale[f'vector_k5_vector9_copy{copy}'] = value

    coefficient = defaultdict(Fraction)
    for label, value in fixed.items():
        if label.startswith(('old_k4_', 'old_k5_')):
            _, k, branch, copy_text = label.split('_')
            copy = int(copy_text.removeprefix('copy'))
            scale_path = BASE / (f'coupled_vector_320_t4_s1_{k}_old_'
                                 f'{branch}_copy{copy}_targeted4_v1.json')
            scale = json.loads(scale_path.read_text())
            assert scale['passed']
            coefficient[label] += value * scale['integer_source_scale']
            bindings.add(scale_path)
        elif label.startswith('vector_k4_scalar_'):
            coefficient[label] += value
        elif label.startswith('vector_k5_vector9_'):
            coefficient[label] += value * descent_scale[label]
        else:
            raise AssertionError(label)
    for term in fit['terms']:
        label = term['label']
        if '_k6_' in label:
            continue
        assert label.startswith(('old_k5_', 'vector_k5_vector9_'))
        # Fit coefficients are in the lower candidate's integer source units.
        coefficient[label] += (Fraction(*term['coefficient']) *
                               term['source_scale'] / lower_common)
    coefficient = {label: value for label, value in coefficient.items() if value}
    assert coefficient
    common = lcm(*(value.denominator for value in coefficient.values()))

    phase_path = ROOT / 'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    bindings.add(phase_path)
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
    dual = [c @ x @ (-c) for x in gamma]
    projected = sextic.projected_actions(gamma, c, metric, dual)
    old_actions = {ext: [[(a, alpha, old.gaussian(value))
                          for a, alpha, value in row] for row in action_rows]
                   for ext, action_rows in projected.items()}
    output = defaultdict(lambda: [0, 0])
    stats = []
    seen = set()
    for k, branch, paths in (
        (4, '84p', [BASE / f'coupled_vector_320_t4_s1_old_transport_k4_84_{a}_{b}_v1.json'
                    for a, b in ((0, 3), (3, 8), (8, 12), (12, 16),
                                 (16, 20), (20, 24), (24, 28), (28, 32))]),
        (4, '84n', [BASE / f'coupled_vector_320_t4_s1_old_transport_k4_84_{a}_{b}_v1.json'
                    for a, b in ((0, 3), (3, 8), (8, 12), (12, 16),
                                 (16, 20), (20, 24), (24, 28), (28, 32))]),
        (5, '36', sorted(BASE.glob('coupled_vector_320_t4_s1_old_transport_k5_36_*_v1.json'))),
        (5, '126', sorted(BASE.glob('coupled_vector_320_t4_s1_old_transport_k5_126_*_v1.json'))),
    ):
        family = '84' if branch.startswith('84') else branch
        exts = list(itertools.combinations(range(9), lowering.LENGTHS[family]))
        transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
        for path in paths:
            receipt = json.loads(path.read_text())
            assert receipt['passed']
            selected = []
            for index, copy in enumerate(receipt['copies']):
                label = f'old_k{k}_{branch}_copy{copy}'
                if label in coefficient:
                    assert label not in seen
                    seen.add(label)
                    weight = common * coefficient[label]
                    assert weight.denominator == 1
                    selected.append((index, int(weight)))
            if not selected:
                continue
            record_path = ROOT / receipt['payload']
            assert sha(record_path) == receipt['payload_sha256']
            bindings.update((path, record_path))
            with gzip.open(record_path, 'rt') as handle:
                records = json.load(handle)['rows']
            records = source_ops.combine(records, selected)
            source, bound = source_ops.exact_source_column(
                records, exts, transformed, spinor)
            assert all((mask & 0xffff).bit_count() == k for _, mask in source)
            forward = image(source, old_actions, output)
            stats.append({'k': k, 'branch': branch, 'copies': receipt['copies'],
                          'terms': len(selected), 'source_keys': len(source),
                          'source_bound': bound, 'forward_records': forward,
                          'target_keys_total': len(output)})
            print('OLD', k, branch, receipt['copies'], len(source),
                  len(output), flush=True)
            del source, records
    high = json.loads(K4_SCALAR.read_text())
    assert high['passed'] and high['multiplicity'] == 2
    for copy, seed in enumerate(high['basis']):
        for leg in (0, 1):
            label = f'vector_k4_scalar_copy{copy}_leg{leg}'
            assert label in coefficient and label not in seen
            seen.add(label)
            weight = common * coefficient[label]
            assert weight.denominator == 1
            records = [[[radical, active, numerator * int(weight), 1]
                        for radical, active, numerator in seed]]
            source, bound = source_ops.exact_source_column(
                records, [()], {(): {leg: 1}}, spinor)
            raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
            raw[leg] = c.astype(complex)
            projected, _ = jet.project(raw, dual, metric)
            actions = {leg: [[(a, alpha, old.gaussian(complex(projected[a][alpha, beta])))
                              for a in range(11) for alpha in range(32)
                              if projected[a][alpha, beta]] for beta in range(32)]}
            forward = image(source, actions, output)
            stats.append({'k': 4, 'branch': 'vector_scalar', 'copy': copy,
                          'leg': leg, 'source_keys': len(source),
                          'source_bound': bound, 'forward_records': forward,
                          'target_keys_total': len(output)})
            print('VECTOR4', copy, leg, len(source), len(output), flush=True)
            del source, records
    exts = [(i,) for i in range(9)]
    transformed = {ext: {2 + axis: value
                         for axis, value in adapter.vector_numerators(ext[0])}
                   for ext in exts}
    selected = []
    for copy in range(13):
        label = f'vector_k5_vector9_copy{copy}'
        if label in coefficient:
            assert label not in seen
            seen.add(label)
            weight = common * coefficient[label]
            assert weight.denominator == 1
            selected.append((copy, int(weight)))
    records = source_ops.combine(descent_rows, selected)
    source, bound = source_ops.exact_source_column(
        records, exts, transformed, spinor)
    assert all((mask & 0xffff).bit_count() == 5 for _, mask in source)
    actions = {}
    for axis in range(2, 11):
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        raw[axis] = c.astype(complex)
        projected, _ = jet.project(raw, dual, metric)
        actions[axis] = [[(a, alpha, old.gaussian(complex(projected[a][alpha, beta])))
                          for a in range(11) for alpha in range(32)
                          if projected[a][alpha, beta]] for beta in range(32)]
    forward = image(source, actions, output)
    stats.append({'k': 5, 'branch': 'vector9', 'terms': len(selected),
                  'source_keys': len(source), 'source_bound': bound,
                  'forward_records': forward,
                  'target_keys_total': len(output)})
    print('VECTOR5', len(source), len(output), flush=True)
    assert seen == set(coefficient)
    correction_keys_visited = len(output)
    off_original_support_visited = sum(key not in baseline for key in output)
    selected_keys_visited = sum(sextic.selected(*key) for key in output)
    prior_selected_coverage_match = selected_keys_visited == (
        gate['target_keys'] + zero_gate['off_original_support_visited'])
    for key, pair in baseline.items():
        slot = output[key]
        slot[0] += common * pair[0]
        slot[1] += common * pair[1]
    first_nonzero = []
    nonzero_count = selected_nonzero_count = 0
    for key, pair in output.items():
        if any(pair):
            nonzero_count += 1
            selected_nonzero_count += sextic.selected(*key)
            if len(first_nonzero) < 8:
                first_nonzero.append([*key, *pair])
    report = {
        'schema': 'coupled-vector-320-t4-s2-grade4-full-target-v2',
        'passed': True, 'exact_zero': nonzero_count == 0,
        'selected_exact_zero': selected_nonzero_count == 0,
        'lower_integer_source_multiplier': lower_common,
        'integer_source_multiplier': common,
        'original_nonzero_keys': len(baseline),
        'target_keys_visited_by_correction': correction_keys_visited,
        'target_keys_in_union': len(output),
        'off_original_support_visited': off_original_support_visited,
        'selected_keys_visited_by_correction': selected_keys_visited,
        'prior_unnormalized_selected_coverage_match': prior_selected_coverage_match,
        'selected_nonzero_residual_keys': selected_nonzero_count,
        'nonzero_keys': nonzero_count, 'first_nonzero': first_nonzero,
        'groups': stats,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': ('Complete unselected grade-four correction image compared '
                     'with the independent full-target defect. K6 sources cannot '
                     'reach grade four. This does not cover grade five or source '
                     'and physical conditions.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'exact_zero': nonzero_count == 0,
                      'selected_nonzero_keys': selected_nonzero_count,
                      'nonzero_keys': nonzero_count,
                      'target_keys_visited': len(output)}), flush=True)


if __name__ == '__main__':
    main()
