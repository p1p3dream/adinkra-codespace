#!/usr/bin/env python3
"""Direct added-source image on an expanded selected grade-five slice."""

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
import direct_splitting_coupled_vector_320_t4_s2_joint79_selected_grade5_4096_v1 as second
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
OUT = BASE / 'coupled_vector_320_t4_s2_joint_grade45_fit_selected_grade5_4096_added_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    fit = json.loads(FIT.read_text())
    assert fit['passed'] and fit['mode'] == 'exact_fit' and fit['exact_zero']
    terms = {term['label']: term for term in fit['terms']}
    assert len(terms) == 104
    old5 = {name: term for name, term in terms.items() if name.startswith('old_k5_')}
    old6 = {name: term for name, term in terms.items() if name.startswith('old_k6_')}
    vector5 = {name: term for name, term in terms.items() if name.startswith('vector_k5_')}
    vector6 = {name: term for name, term in terms.items() if name.startswith('vector_k6_')}
    assert (len(old5), len(old6), len(vector5), len(vector6)) == (62, 32, 10, 0)
    common = fit['common_integer_multiplier']
    bindings = {Path(__file__), FIT, second.DEFECT, Path(second.__file__),
                Path(source_ops.__file__), Path(filtered.__file__),
                Path(old.__file__), Path(lowering.__file__), Path(sextic.__file__),
                Path(jet.__file__), Path(scalar.__file__), Path(cd.__file__),
                Path(adapter.__file__)}
    defect = json.loads(second.DEFECT.read_text())
    keys, _, counts = second.holdout_keys(defect, bindings)
    assert len(keys) == counts['5'] == 4096
    first = json.loads(second.FIRST.read_text())
    assert not keys & {tuple(row[:3]) for row in first['residual_rows']}
    bindings.add(second.FIRST)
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
    seen5, seen6 = set(), set()
    for k, family, seen in ((5, old5, seen5), (6, old6, seen6)):
        branches = ('36', '126') if k == 5 else ('84p', '84n')
        for branch in branches:
            label = '84' if branch.startswith('84') else branch
            stem = (f'coupled_vector_320_t4_s1_old_transport_k5_{label}_'
                    if k == 5 else f'coupled_vector_320_t4_s2_old_transport_k6_{label}_')
            for path in sorted(BASE.glob(f'{stem}*_v1.json')):
                receipt = json.loads(path.read_text())
                selected = []
                for j, copy in enumerate(receipt['copies']):
                    name = f'old_k{k}_{branch}_copy{copy}'
                    if name not in family:
                        continue
                    assert name not in seen
                    seen.add(name)
                    term = family[name]
                    weight = Fraction(*term['coefficient'])*common*term['source_scale']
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
                exts = list(itertools.combinations(range(9), lowering.LENGTHS[label]))
                transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
                physical, bound, included = filtered.filtered_exact_source(
                    records, exts, transformed, spinor, allowed)
                forward = second.image(out, physical, old_actions, keys, masks)
                stats.append({'k': k, 'branch': branch, 'copies': receipt['copies'],
                              'selected_terms': len(selected), 'source_keys': len(physical),
                              'source_bound': bound, 'included_records': included,
                              'forward_records': forward})
                print('OLD', k, branch, receipt['copies'], len(physical), forward,
                      flush=True)
    assert seen5 == set(old5) and seen6 == set(old6)
    vector_actions = {}
    for axis in range(2, 11):
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        raw[axis] = c.astype(complex)
        projected, _ = jet.project(raw, dual, metric)
        vector_actions[axis] = [[(a, alpha, old.gaussian(complex(projected[a][alpha, beta])))
                                 for a in range(11) for alpha in range(32)
                                 if projected[a][alpha, beta]] for beta in range(32)]
    descent = json.loads(second.VECTOR9_K5.read_text())
    payload = ROOT / descent['payload']
    assert descent['passed'] and sha(payload) == descent['payload_sha256']
    bindings.update((second.VECTOR9_K5, payload))
    with gzip.open(payload, 'rt') as handle:
        rows = json.load(handle)['rows']
    selected = []
    for copy in range(13):
        name = f'vector_k5_vector9_copy{copy}'
        if name not in vector5:
            continue
        term = vector5[name]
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
    forward = second.image(out, physical, vector_actions, keys, masks)
    stats.append({'k': 5, 'branch': 'vector9', 'selected_terms': len(selected),
                  'source_keys': len(physical), 'source_bound': bound,
                  'included_records': included, 'forward_records': forward})
    print('VECTOR9', len(physical), forward, flush=True)
    high_path = BASE / 'coupled_vector_320_theta10_highest_k4_scalar_v1.json'
    high = json.loads(high_path.read_text())
    assert high['passed'] and high['multiplicity'] == 2
    bindings.add(high_path)
    for name, term in vector6.items():
        assert name.startswith('vector_k6_scalar_copy')
        copy, leg = [int(x) for x in name.split('copy')[1].split('_leg')]
        weight = Fraction(*term['coefficient'])*common*term['source_scale']
        assert weight.denominator == 1
        seed = high['basis'][copy]
        records = [[[active, radical, coefficient*int(weight), 1]
                    for radical, active, coefficient in seed]]
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        raw[leg] = c.astype(complex)
        projected, _ = jet.project(raw, dual, metric)
        actions = {leg: [[(a, alpha, old.gaussian(complex(projected[a][alpha, beta])))
                          for a in range(11) for alpha in range(32)
                          if projected[a][alpha, beta]] for beta in range(32)]}
        physical, bound, included = filtered.filtered_exact_source(
            records, [()], {(): {leg: 1}}, spinor, allowed)
        forward = second.image(out, physical, actions, keys, masks)
        stats.append({'k': 6, 'branch': 'vector_scalar', 'copy': copy,
                      'null_leg': leg, 'source_keys': len(physical),
                      'source_bound': bound, 'included_records': included,
                      'forward_records': forward})
        print('VECTOR SCALAR', copy, leg, len(physical), forward, flush=True)
    rows = [[*key, *out[key]] for key in sorted(keys) if any(out[key])]
    report = {
        'schema': 'coupled-vector-320-t4-s2-joint-grade45-fit-selected-grade5-4096-added-v1',
        'passed': True, 'fit': str(FIT.relative_to(ROOT)),
        'added_terms': len(terms), 'integer_source_multiplier': common,
        'target_keys': len(keys), 'selected_keys': [list(key) for key in sorted(keys)],
        'nonzero_added_keys': len(rows), 'added_rows': rows,
        'groups': stats,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': ('Direct physical source image of the added 104-term correction '
                     'on 4,096 selected grade-five keys disjoint from both prior '
                     '96-key guards. This receipt '
                     'does not include the preceding fixed candidate residual, '
                     'so it is not a zero test by itself.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'nonzero_added_keys': len(rows)}), flush=True)


if __name__ == '__main__':
    main()
