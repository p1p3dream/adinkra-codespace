#!/usr/bin/env python3
"""Test the fitted source against the earlier 44,529-row grade-four guard."""

import gzip
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s2_joint79_fresh_grade4_v1 as fresh
import direct_splitting_coupled_vector_320_t4_s4_mixed_full_replay_v1 as source_ops
import direct_splitting_coupled_vector_320_t4_s1_k5_old_targeted4_image_v1 as filtered
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
import p06_grade24_h3_type768_physical_source as adapter

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
FIT = BASE / 'coupled_vector_320_t4_s2_joint_grade45_incremental_95f666cd014a_v2_exact_v2.json'
GUARD = BASE / 'coupled_vector_320_t4_s2_grade4_holdout_joint_79_exact_v1.json'
OLD_GRADE4 = BASE / 'coupled_vector_320_t4_s1_grade4_joint_selected_reduce_v1.json'
OUT = BASE / 'coupled_vector_320_t4_s2_joint_grade45_fit_original_grade4_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    fit = json.loads(FIT.read_text())
    prior = json.loads(GUARD.read_text())
    assert fit['passed'] and fit['mode'] == 'exact_fit' and fit['exact_zero']
    assert prior['passed'] and prior['exact_guard_zero'] and prior['visited_coordinate_keys'] == 59416
    terms = {term['label']: term for term in fit['terms']}
    assert len(terms) == 104
    old_terms = {label: term for label, term in terms.items()
                 if label.startswith('old_k5_')}
    vector_terms = {label: term for label, term in terms.items()
                    if label.startswith('vector_k5_')}
    assert len(old_terms) == 62 and len(vector_terms) == 10
    assert len(terms) - len(old_terms) - len(vector_terms) == 32
    common = fit['common_integer_multiplier']
    bindings = {Path(__file__), FIT, GUARD, OLD_GRADE4,
                Path(source_ops.__file__), Path(filtered.__file__),
                Path(old.__file__), Path(lowering.__file__), Path(sextic.__file__),
                Path(jet.__file__), Path(scalar.__file__), Path(cd.__file__),
                Path(adapter.__file__)}
    old_grade4 = json.loads(OLD_GRADE4.read_text())
    payload = ROOT / old_grade4['payload']
    assert old_grade4['passed'] and old_grade4['nonzero_selected_grade4_residual_keys'] == 44529
    assert sha(payload) == old_grade4['payload_sha256']
    bindings.add(payload)
    with gzip.open(payload, 'rt') as handle:
        rows = json.load(handle)['rows']
    assert len(rows) == 44529
    stride = max(1, len(rows) // 96)
    keys = {tuple(rows[i][:3]) for i in range(0, len(rows), stride)}
    keys = set(sorted(keys)[:96])
    assert len(keys) == 96 and all((mask & 0xffff).bit_count() == 4 for _, _, mask in keys)
    masks = {mask for _, _, mask in keys}
    allowed = {mask | (1 << beta) for mask in masks
               for beta in range(32) if not mask >> beta & 1}
    phase_path = ROOT / 'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    bindings.add(phase_path)
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1]*9
    dual = [c @ x @ (-c) for x in gamma]
    projected = sextic.projected_actions(gamma, c, metric, dual)
    old_actions = {ext: [[(a, alpha, old.gaussian(value))
                          for a, alpha, value in row] for row in rows]
                   for ext, rows in projected.items()}
    out = defaultdict(lambda: [0, 0])
    stats = []
    seen = set()
    for branch in ('36', '126'):
        for path in sorted(BASE.glob(f'coupled_vector_320_t4_s1_old_transport_k5_{branch}_*_v1.json')):
            receipt = json.loads(path.read_text())
            selected = []
            for j, copy in enumerate(receipt['copies']):
                label = f'old_k5_{branch}_copy{copy}'
                if label not in old_terms:
                    continue
                assert label not in seen
                seen.add(label)
                term = old_terms[label]
                coefficient = Fraction(*term['coefficient'])
                weight = coefficient*common*term['source_scale']
                assert weight.denominator == 1
                selected.append((j, int(weight)))
            if not selected:
                continue
            payload = ROOT / receipt['payload']
            assert receipt['passed'] and sha(payload) == receipt['payload_sha256']
            bindings.update((path, payload))
            with gzip.open(payload, 'rt') as handle:
                rows = json.load(handle)['rows']
            records = source_ops.combine(rows, selected)
            assert all(item[3] == 1 for row in records for item in row)
            exts = list(itertools.combinations(range(9), lowering.LENGTHS[branch]))
            transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
            physical, bound, included = filtered.filtered_exact_source(
                records, exts, transformed, spinor, allowed)
            forward = fresh.image(out, physical, old_actions, keys, masks)
            stats.append({'branch': branch, 'copies': receipt['copies'],
                          'selected_terms': len(selected), 'source_keys': len(physical),
                          'source_bound': bound, 'included_records': included,
                          'forward_records': forward})
            print('OLD', branch, receipt['copies'], len(physical), forward, flush=True)
    assert seen == set(old_terms)
    descent_path = fresh.VECTOR9_K5
    descent = json.loads(descent_path.read_text())
    payload = ROOT / descent['payload']
    assert descent['passed'] and sha(payload) == descent['payload_sha256']
    bindings.update((descent_path, payload))
    with gzip.open(payload, 'rt') as handle:
        rows = json.load(handle)['rows']
    selected = []
    for copy in range(13):
        label = f'vector_k5_vector9_copy{copy}'
        if label not in vector_terms:
            continue
        term = vector_terms[label]
        weight = Fraction(*term['coefficient'])*common*term['source_scale']
        assert weight.denominator == 1
        selected.append((copy, int(weight)))
    records = source_ops.combine(rows, selected)
    assert all(item[3] == 1 for row in records for item in row)
    exts = [(i,) for i in range(9)]
    transformed = {ext: {2 + axis: value
                         for axis, value in adapter.vector_numerators(ext[0])}
                   for ext in exts}
    physical, bound, included = filtered.filtered_exact_source(
        records, exts, transformed, spinor, allowed)
    vector_actions = {}
    for axis in range(2, 11):
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        raw[axis] = c.astype(complex)
        projected, _ = jet.project(raw, dual, metric)
        vector_actions[axis] = [[(a, alpha, old.gaussian(complex(projected[a][alpha, beta])))
                                 for a in range(11) for alpha in range(32)
                                 if projected[a][alpha, beta]] for beta in range(32)]
    forward = fresh.image(out, physical, vector_actions, keys, masks)
    stats.append({'branch': 'vector9', 'selected_terms': len(selected),
                  'source_keys': len(physical), 'source_bound': bound,
                  'included_records': included, 'forward_records': forward})
    print('VECTOR9', len(physical), forward, flush=True)
    nonzero = [[*key, *out[key]] for key in sorted(keys) if any(out[key])]
    report = {
        'schema': 'coupled-vector-320-t4-s2-joint-grade45-fit-original-grade4-v1',
        'passed': True, 'fit': str(FIT.relative_to(ROOT)),
        'added_terms': len(terms), 'grade4_active_terms': len(old_terms) + len(vector_terms),
        'integer_source_multiplier': common, 'target_keys': len(keys),
        'nonzero_keys': len(nonzero), 'first_nonzero': nonzero[:8],
        'groups': stats,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': ('Direct replay of the complete-family 104-term correction on '
                     '96 deterministic keys from the original 44,529-row s1-derived '
                     'grade-four guard. The preceding fixed candidate is certified '
                     'zero on that guard. K6 cannot reach grade four. A pass or '
                     'failure is restricted to these sampled keys.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'nonzero_keys': len(nonzero)}), flush=True)


if __name__ == '__main__':
    main()
