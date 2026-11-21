#!/usr/bin/env python3
"""Expanded selected grade-five residual for the fixed lower-order source."""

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
import direct_splitting_coupled_vector_320_t4_s4_mixed_full_replay_v1 as exact_source
import direct_splitting_coupled_vector_320_t4_s4_selected_defect_v1 as prior
import direct_splitting_coupled_vector_320_t4_s1_k4_old_targeted4_image_v1 as filtered
import direct_splitting_coupled_vector_320_t4_s1_grade2_old_k3_probe_v1 as probe
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
import p06_grade24_h3_type768_physical_source as adapter

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
SOLUTION = BASE/'coupled_vector_320_t4_s2_on_s1_channel_screen_v1.json'
DELTA = BASE/'coupled_vector_320_t4_s2_grade4_holdout_joint_79_exact_v1.json'
DEFECT = BASE/'coupled_vector_320_t4_s2_selected_defect_v1.json'
OLD_GRADE2 = BASE/'coupled_vector_320_t4_s1_grade2_old_k3_36_0_15_probe_v1.json'
OLD_GRADE3 = BASE/'coupled_vector_320_t4_s1_grade3_probe_residual_v1.json'
OLD_GRADE4 = BASE/'coupled_vector_320_t4_s1_grade4_joint_selected_reduce_v1.json'
K4_SCALAR = BASE/'coupled_vector_320_theta10_highest_k4_scalar_v1.json'
VECTOR9_K5 = BASE/'coupled_vector_320_theta10_vector_descent_k5_v1.json'
OUT = BASE/'coupled_vector_320_t4_s2_joint79_selected_grade5_4096_v1.json'
FIRST = BASE/'coupled_vector_320_t4_s2_joint79_fresh_grade5_full_residual_v1.json'
SECOND = BASE/'coupled_vector_320_t4_s2_joint79_fresh_grade5_full_residual_v2.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def holdout_keys(receipt, bindings):
    payload = ROOT/receipt['payload']
    assert sha(payload) == receipt['payload_sha256']
    bindings.update((DEFECT, payload))
    with gzip.open(payload, 'rt') as handle:
        rows = json.load(handle)['rows']
    excluded = set()
    for path in (OLD_GRADE2, OLD_GRADE3, OLD_GRADE4):
        old_receipt = json.loads(path.read_text())
        old_payload = ROOT/old_receipt['payload']
        assert old_receipt['passed'] and sha(old_payload) == old_receipt['payload_sha256']
        bindings.update((path, old_payload))
        with gzip.open(old_payload, 'rt') as handle:
            data = json.load(handle)
        if path == OLD_GRADE2:
            excluded.update(tuple(row[:3]) for col in data['columns']
                            for row in col['rows'])
        else:
            excluded.update(tuple(row[:3]) for row in data['rows'])
    assert len(excluded) == 9105+26792+44529
    prior_keys = set()
    for grade in (2, 3, 4):
        grade_rows = [row for row in rows if (row[2] & 0xffff).bit_count() == grade]
        stride = max(1, len(grade_rows)//128)
        picked = [row for i, row in enumerate(grade_rows)
                  if i % stride == 1 and tuple(row[:3]) not in excluded]
        assert len(picked) >= 60, (grade, len(picked))
        prior_keys.update(tuple(row[:3]) for row in picked[:96])
    grade_rows = [row for row in rows if (row[2] & 0xffff).bit_count() == 5]
    for path in (FIRST, SECOND):
        prior = json.loads(path.read_text())
        assert prior['passed'] and prior['nonzero_holdout_keys'] == 96
        prior_keys.update(tuple(row[:3]) for row in prior['residual_rows'])
        bindings.add(path)
    stride = max(1, len(grade_rows)//8192)
    picked = [row for i, row in enumerate(grade_rows)
              if i % stride == 23 and tuple(row[:3]) not in excluded
              and tuple(row[:3]) not in prior_keys]
    assert len(picked) >= 4096, len(picked)
    chosen = picked[:4096]
    keys = {tuple(row[:3]) for row in chosen}
    assert len(keys) == len(chosen)
    return keys, {tuple(row[:3]): tuple(row[3:]) for row in chosen}, {'5': 4096}


def image(out, source, actions, keys, masks):
    forward = 0
    for (external, mask), pair in source.items():
        remaining = mask
        while remaining:
            bit = remaining & -remaining
            beta = bit.bit_length()-1
            remaining ^= bit
            target = mask ^ bit
            if target not in masks:
                continue
            orientation = -1 if (mask & (bit-1)).bit_count() & 1 else 1
            for a, alpha, action in actions[external][beta]:
                key = (a, alpha, target)
                if key not in keys:
                    continue
                re, im = prior.mul(pair, action)
                slot = out[key]
                slot[0] += orientation*re
                slot[1] += orientation*im
                forward += 1
    return forward


def old_group(k, branch, start, stop, coefficients, common, spinor,
              actions, allowed, keys, masks, out, bindings):
    label = '84' if branch.startswith('84') else branch
    prefix = 's1' if k in (4, 5) else 's0'
    path = BASE/f'coupled_vector_320_t4_{prefix}_old_transport_k{k}_{label}_{start}_{stop}_v1.json'
    receipt = json.loads(path.read_text())
    assert receipt['passed'] and receipt['copies'] == list(range(start, stop))
    payload = ROOT/receipt['payload']
    assert sha(payload) == receipt['payload_sha256']
    bindings.update((path, payload))
    with gzip.open(payload, 'rt') as handle:
        rows = json.load(handle)['rows']
    selected = []
    for copy in range(start, stop):
        name = f'old_k{k}_{branch}_copy{copy}'
        if name not in coefficients:
            continue
        weight = common*coefficients[name]
        if k in (4, 5):
            scale_path = (BASE/f'coupled_vector_320_t4_s1_k4_old_{branch}_copy{copy}_targeted4_v1.json'
                          if k == 4 else
                          BASE/f'coupled_vector_320_t4_s1_k5_old_{branch}_copy{copy}_targeted4_v1.json')
            scale_receipt = json.loads(scale_path.read_text())
            assert scale_receipt['passed']
            weight *= scale_receipt['integer_source_scale']
            bindings.add(scale_path)
        assert weight.denominator == 1
        selected.append((receipt['copies'].index(copy), int(weight)))
    if not selected:
        return None
    records = exact_source.combine(rows, selected)
    assert all(item[3] == 1 for row in records for item in row)
    exts = list(itertools.combinations(range(9), lowering.LENGTHS[label]))
    transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
    source, bound, included = filtered.filtered_exact_source(
        records, exts, transformed, spinor, allowed)
    forward = image(out, source, actions, keys, masks)
    stats = {'k': k, 'branch': branch, 'group': [start, stop],
             'terms': len(selected), 'filtered_source_keys': len(source),
             'included_abstract_records': included,
             'source_assembly_L1_bound': bound, 'targeted_forward_records': forward}
    print('GROUP', k, branch, start, stop, stats['filtered_source_keys'],
          forward, flush=True)
    return stats


def main():
    assert not OUT.exists()
    solution = json.loads(SOLUTION.read_text())
    delta = json.loads(DELTA.read_text())
    defect = json.loads(DEFECT.read_text())
    assert solution['passed'] and solution['tested_projection_zero']
    assert delta['passed'] and delta['exact_guard_zero']
    assert defect['passed'] and defect['selected_nonzero_target_keys'] == 1001231
    coefficients = defaultdict(Fraction)
    base_common = solution['common_integer_multiplier']
    for term in solution['nonzero_terms']:
        coefficients[term['label']] += Fraction(*term['coefficient'])
    for term in delta['terms']:
        coefficients[term['label']] += Fraction(*term['coefficient']) / base_common
    common = lcm(*(value.denominator for value in coefficients.values()))
    bindings = {Path(__file__), SOLUTION, DELTA, K4_SCALAR, VECTOR9_K5,
                Path(exact_source.__file__), Path(filtered.__file__),
                Path(probe.__file__), Path(jet.__file__), Path(adapter.__file__)}
    keys, baseline, selected_counts = holdout_keys(defect, bindings)
    first = json.loads(FIRST.read_text())
    first_keys = {tuple(row[:3]) for row in first['residual_rows']}
    second = json.loads(SECOND.read_text())
    second_keys = {tuple(row[:3]) for row in second['residual_rows']}
    assert first['passed'] and second['passed']
    assert len(first_keys) == len(second_keys) == 96
    assert not keys & (first_keys | second_keys)
    bindings.update((FIRST, SECOND))
    masks = {mask for _, _, mask in keys}
    allowed = {mask | (1 << beta) for mask in masks
               for beta in range(32) if not mask >> beta & 1}
    phase_path = ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    bindings.add(phase_path)
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual = [c @ x @ (-c) for x in gamma]
    projected = sextic.projected_actions(gamma, c, metric, dual)
    old_actions = {ext: [[(a, alpha, old.gaussian(value))
                          for a, alpha, value in row] for row in rows]
                   for ext, rows in projected.items()}
    vector_actions = {}
    for leg in (0, 1):
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        raw[leg] = c.astype(complex)
        projected, _ = jet.project(raw, dual, metric)
        vector_actions[leg] = [[(a, alpha, old.gaussian(complex(projected[a][alpha, beta])))
                                for a in range(11) for alpha in range(32)
                                if projected[a][alpha, beta]] for beta in range(32)]
    vector9_actions = {}
    for axis in range(2, 11):
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        raw[axis] = c.astype(complex)
        projected, _ = jet.project(raw, dual, metric)
        vector9_actions[axis] = [[(a, alpha, old.gaussian(complex(projected[a][alpha, beta])))
                                  for a in range(11) for alpha in range(32)
                                  if projected[a][alpha, beta]] for beta in range(32)]
    out = defaultdict(lambda: [0, 0])
    stats = []
    stats.append(old_group(2, '84p', 0, 13, coefficients, common, spinor,
                           old_actions, allowed, keys, masks, out, bindings))
    for branch, groups in (('36', ((0, 15),)),
                           ('126', ((0, 5), (5, 10), (10, 15), (15, 20), (20, 23)))):
        for start, stop in groups:
            stats.append(old_group(3, branch, start, stop, coefficients, common,
                                   spinor, old_actions, allowed, keys, masks, out, bindings))
    for branch in ('84p', '84n'):
        for start, stop in ((0, 3), (3, 8), (8, 12), (12, 16),
                            (16, 20), (20, 24), (24, 28), (28, 32)):
            stats.append(old_group(4, branch, start, stop, coefficients, common,
                                   spinor, old_actions, allowed, keys, masks, out, bindings))
    for branch, groups in (('36', ((0, 1), (1, 4), (4, 8), (8, 12), (12, 16))),
                           ('126', ((0, 1),))):
        for start, stop in groups:
            stats.append(old_group(5, branch, start, stop, coefficients, common,
                                   spinor, old_actions, allowed, keys, masks, out, bindings))
    high = json.loads(K4_SCALAR.read_text())
    assert high['passed'] and high['multiplicity'] == 2
    for copy, seed in enumerate(high['basis']):
        for leg in (0, 1):
            name = f'vector_k4_scalar_copy{copy}_leg{leg}'
            weight = common*coefficients[name]
            assert weight.denominator == 1
            records = [[[radical, active, coefficient*int(weight), 1]
                        for radical, active, coefficient in seed]]
            source, bound, included = filtered.filtered_exact_source(
                records, [()], {(): {leg: 1}}, spinor, allowed)
            forward = image(out, source, vector_actions, keys, masks)
            stats.append({'k': 4, 'branch': 'vector_scalar', 'copy': copy,
                          'leg': leg, 'filtered_source_keys': len(source),
                          'included_abstract_records': included,
                          'source_assembly_L1_bound': bound,
                          'targeted_forward_records': forward})
            print('VECTOR', 4, copy, leg, len(source), forward, flush=True)
    descent = json.loads(VECTOR9_K5.read_text())
    assert descent['passed'] and descent['copies'] == 13
    source_payload = ROOT/descent['payload']
    assert sha(source_payload) == descent['payload_sha256']
    bindings.add(source_payload)
    with gzip.open(source_payload, 'rt') as handle:
        descent_rows = json.load(handle)['rows']
    exts = [(i,) for i in range(9)]
    transformed = {ext: {2+axis: value
                         for axis, value in adapter.vector_numerators(ext[0])}
                   for ext in exts}
    selected = []
    for copy in range(13):
        name = f'vector_k5_vector9_copy{copy}'
        scale = 1
        for row in descent_rows:
            for item in row[copy]:
                scale = lcm(scale, item[3])
        weight = common*coefficients[name]*scale
        assert weight.denominator == 1
        selected.append((copy, int(weight)))
    records = exact_source.combine(descent_rows, selected)
    assert all(item[3] == 1 for row in records for item in row)
    source, bound, included = filtered.filtered_exact_source(
        records, exts, transformed, spinor, allowed)
    forward = image(out, source, vector9_actions, keys, masks)
    stats.append({'k': 5, 'branch': 'vector9', 'terms': len(selected),
                  'filtered_source_keys': len(source),
                  'included_abstract_records': included,
                  'source_assembly_L1_bound': bound,
                  'targeted_forward_records': forward})
    print('VECTOR9', len(source), forward, flush=True)
    residual = []
    for key in sorted(keys):
        value = (out[key][0]+common*baseline[key][0],
                 out[key][1]+common*baseline[key][1])
        if any(value):
            residual.append([*key, *value])
    report = {
        'schema': 'coupled-vector-320-t4-s2-joint79-selected-grade5-4096-v1',
        'passed': True, 'holdout_zero': not residual,
        'integer_source_multiplier': common, 'holdout_keys': len(keys),
        'holdout_keys_by_grade': selected_counts,
        'nonzero_holdout_keys': len(residual), 'first_nonzero': residual[:8],
        'residual_rows': residual, 'selected_keys': [list(key) for key in sorted(keys)],
        'groups': stats,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': ('Expanded 4,096-key selected grade-five direct-source '
                     'replay of the fixed 105-plus-65-term candidate. Keys are '
                     'disjoint from both prior 96-key grade-five guards. Combine '
                     'with the independently replayed 104-term correction before '
                     'judging the full candidate.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'holdout_zero': not residual, 'nonzero': len(residual),
                      'by_grade': selected_counts}), flush=True)


if __name__ == '__main__':
    main()
