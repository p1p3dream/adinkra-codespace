#!/usr/bin/env python3
"""Direct-source 192-key canary for the incremental k5/k6 correction."""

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
import direct_splitting_coupled_vector_320_t4_s2_joint_grade45_incremental_exact_v2 as images
import direct_splitting_coupled_vector_320_t4_s4_mixed_full_replay_v1 as source_ops
import direct_splitting_coupled_vector_320_t4_s4_selected_defect_v1 as prior
import direct_splitting_coupled_vector_320_t4_s1_k5_old_targeted4_image_v1 as filtered
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_type768_physical_source as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
SOURCE = BASE / 'coupled_vector_320_t4_s2_joint_grade45_incremental_95f666cd014a_v2.json'
GRADE4 = BASE / 'coupled_vector_320_t4_s2_grade4_holdout_residual_v1.json'
GRADE5 = BASE / 'coupled_vector_320_t4_s2_joint79_fresh_grade5_full_residual_v1.json'
DEFECT = BASE / 'coupled_vector_320_t4_s3_selected_defect_v1.json'
OLD_FIT = BASE / 'coupled_vector_320_t4_s3_reused96_k5_exact_v1.json'
FIT = BASE / 'coupled_vector_320_t4_s3_candidate_grade45_k56_exact_v1.json'
PHASE = ROOT / 'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
OUT = BASE / 'coupled_vector_320_t4_s3_candidate_grade45_direct_canary_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def forward(source, actions, keys, masks, output):
    count = 0
    for (external, mask), pair in source.items():
        remaining = mask
        while remaining:
            bit = remaining & -remaining
            beta = bit.bit_length()-1
            remaining ^= bit
            target = mask ^ bit
            if target not in masks:
                continue
            sign = -1 if (mask & (bit-1)).bit_count() & 1 else 1
            for a, alpha, action in actions[external][beta]:
                key = (a, alpha, target)
                if key not in keys:
                    continue
                re, im = prior.mul(pair, action)
                output[key][0] += sign*re
                output[key][1] += sign*im
                count += 1
    return count


def main():
    assert not OUT.exists()
    receipts = [json.loads(path.read_text()) for path in
                (SOURCE, GRADE4, GRADE5, DEFECT, OLD_FIT, FIT)]
    screen, grade4, grade5, defect, old_fit, fit = receipts
    assert all(x['passed'] for x in receipts)
    keys4 = {tuple(row[:3]) for row in grade4['residual_rows']}
    keys5 = {tuple(row[:3]) for row in grade5['residual_rows']}
    keys = keys4 | keys5
    assert len(keys4) == len(keys5) == 96 and len(keys) == 192
    masks = {key[2] for key in keys}
    allowed = {mask | (1 << beta) for mask in masks
               for beta in range(32) if not (mask >> beta) & 1}
    columns, image_bindings = images.read_columns(screen)
    by_label = {label: (column, scale) for label, column, scale in
                zip(screen['column_labels'], columns, screen['source_scales'])}
    new = {term['label']: Fraction(*term['incremental_image_coefficient'])
           for term in fit['terms']}
    assert len(new) == 119
    assert set(new) <= set(by_label)
    common = lcm(*(value.denominator for value in new.values()))
    abstract = {label: common*value*by_label[label][1]
                for label, value in new.items()}
    assert all(value.denominator == 1 for value in abstract.values())
    abstract = {label: int(value) for label, value in abstract.items()}
    phase = json.loads(PHASE.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual = [c @ x @ (-c) for x in gamma]
    projected = sextic.projected_actions(gamma, c, metric, dual)
    old_actions = {ext: [[(a, alpha, old.gaussian(value))
                          for a, alpha, value in row] for row in rows]
                   for ext, rows in projected.items()}
    bindings = {Path(__file__), SOURCE, GRADE4, GRADE5, DEFECT, OLD_FIT,
                FIT, PHASE, Path(images.__file__), Path(source_ops.__file__),
                Path(prior.__file__), Path(filtered.__file__), Path(old.__file__),
                Path(lowering.__file__), Path(sextic.__file__), Path(jet.__file__),
                Path(scalar.__file__), Path(adapter.__file__), Path(cd.__file__)}
    bindings |= image_bindings
    output = defaultdict(lambda: [0, 0])
    groups = []
    seen = set()
    for k, branch in ((5, '36'), (5, '126'), (6, '84p'), (6, '84n')):
        family = '84' if branch.startswith('84') else branch
        prefix = f'coupled_vector_320_t4_s{1 if k == 5 else 2}_old_transport_k{k}_{family}_'
        for path in sorted(BASE.glob(prefix+'*_v1.json')):
            receipt = json.loads(path.read_text())
            assert receipt['passed']
            chosen = []
            for index, copy in enumerate(receipt['copies']):
                label = f'old_k{k}_{branch}_copy{copy}'
                if label in abstract:
                    assert label not in seen
                    seen.add(label)
                    chosen.append((index, abstract[label]))
            if not chosen:
                continue
            payload = ROOT / receipt['payload']
            assert sha(payload) == receipt['payload_sha256']
            bindings.update((path, payload))
            with gzip.open(payload, 'rt') as handle:
                records = json.load(handle)['rows']
            records = source_ops.combine(records, chosen)
            assert all(item[3] == 1 for row in records for item in row)
            exts = list(itertools.combinations(range(9), lowering.LENGTHS[family]))
            transform = {ext: old.vector_transport(ext, branch) for ext in exts}
            source, bound, included = filtered.filtered_exact_source(
                records, exts, transform, spinor, allowed)
            count = forward(source, old_actions, keys, masks, output)
            groups.append([k, branch, len(chosen), len(source), included, count, bound])
            print('OLD', k, branch, len(chosen), len(source), count, flush=True)
    descent_path = BASE / 'coupled_vector_320_theta10_vector_descent_k5_v1.json'
    descent = json.loads(descent_path.read_text())
    assert descent['passed']
    payload = ROOT / descent['payload']
    assert sha(payload) == descent['payload_sha256']
    bindings.update((descent_path, payload))
    with gzip.open(payload, 'rt') as handle:
        records = json.load(handle)['rows']
    chosen = []
    for copy in range(13):
        label = f'vector_k5_vector9_copy{copy}'
        if label in abstract:
            seen.add(label)
            chosen.append((copy, abstract[label]))
    assert len(chosen) == 10
    records = source_ops.combine(records, chosen)
    exts = [(i,) for i in range(9)]
    transform = {ext: {2+axis: coefficient
                       for axis, coefficient in adapter.vector_numerators(ext[0])}
                 for ext in exts}
    source, bound, included = filtered.filtered_exact_source(
        records, exts, transform, spinor, allowed)
    vector_actions = {}
    for axis in range(2, 11):
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        raw[axis] = c.astype(complex)
        projected, _ = jet.project(raw, dual, metric)
        vector_actions[axis] = [[(a, alpha,
                                  old.gaussian(complex(projected[a][alpha,beta])))
                                 for a in range(11) for alpha in range(32)
                                 if projected[a][alpha,beta]]
                                for beta in range(32)]
    count = forward(source, vector_actions, keys, masks, output)
    groups.append([5, 'vector9', len(chosen), len(source), included, count, bound])
    print('VECTOR', len(chosen), len(source), count, flush=True)
    assert seen == set(abstract), sorted(set(abstract)-seen)
    expected = defaultdict(lambda: [0, 0])
    for label, value in new.items():
        column = by_label[label][0]
        coeff = common*value
        assert coeff.denominator == 1
        for key in keys:
            pair = column.get(key, (0, 0))
            expected[key][0] += int(coeff)*pair[0]
            expected[key][1] += int(coeff)*pair[1]
    mismatches = [[*key, *output[key], *expected[key]] for key in sorted(keys)
                  if output[key] != expected[key]]
    assert not mismatches, mismatches[:3]
    report = {
        'schema': 'coupled-vector-320-t4-s3-candidate-grade45-direct-canary-v1',
        'passed': True,
        'target_keys': len(keys),
        'source_terms': len(new),
        'integer_source_multiplier': common,
        'direct_image_matches_saved_images': True,
        'mismatches': 0,
        'groups': groups,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': ('Filtered direct-source reconstruction of the 119-term '
                     'incremental image on 192 selected keys. Old 81-term '
                     'candidate and original defect use prior certificates. '
                     'Other selected and full target keys remain untested.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'groups': len(groups), 'matched': True}), flush=True)


if __name__ == '__main__':
    main()
