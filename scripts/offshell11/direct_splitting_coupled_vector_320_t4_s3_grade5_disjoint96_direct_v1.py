#!/usr/bin/env python3
"""Disjoint exact grade-five direct-source holdout for the current s3 candidate."""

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
import direct_splitting_coupled_vector_320_t4_s3_candidate_grade45_direct_canary_v1 as prior_canary

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
MANIFEST = BASE / 'coupled_vector_320_t4_s3_grade5_disjoint96_manifest_v1.json'
SCREEN = BASE / 'coupled_vector_320_t4_s2_joint_grade45_incremental_95f666cd014a_v2.json'
OLD_FIT = BASE / 'coupled_vector_320_t4_s3_reused96_k5_exact_v1.json'
NEW_FIT = BASE / 'coupled_vector_320_t4_s3_candidate_grade45_k56_exact_v1.json'
PHASE = ROOT / 'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
OUT = BASE / 'coupled_vector_320_t4_s3_grade5_disjoint96_direct_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    manifest, screen, old_fit, new_fit = [json.loads(path.read_text())
        for path in (MANIFEST, SCREEN, OLD_FIT, NEW_FIT)]
    assert all(x['passed'] for x in (manifest, screen, old_fit, new_fit))
    keys = {tuple(row[:3]) for row in manifest['original_defect_rows']}
    baseline = {tuple(row[:3]): tuple(row[3:])
                for row in manifest['original_defect_rows']}
    assert len(keys) == len(baseline) == 96
    masks = {key[2] for key in keys}
    allowed = {mask | (1 << beta) for mask in masks
               for beta in range(32) if not (mask >> beta) & 1}
    scales = dict(zip(screen['column_labels'], screen['source_scales']))
    coefficients = {term['label']: Fraction(*term['incremental_image_coefficient'])
                    for term in new_fit['terms']}
    assert len(coefficients) == 119
    for term in old_fit['terms']:
        label = term['label']
        assert label in coefficients and scales[label] == term['integer_source_scale']
        coefficients[label] += Fraction(*term['integer_scaled_image_coefficient'])
    common = lcm(*(value.denominator for value in coefficients.values()))
    abstract = {label: common*value*scales[label]
                for label, value in coefficients.items()}
    assert all(value.denominator == 1 for value in abstract.values())
    abstract = {label: int(value) for label, value in abstract.items()}
    phase = json.loads(PHASE.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = prior_canary.scalar.frame()
    spinor = prior_canary.old.spinor_maps(
        g, c, phase, prior_canary.cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual = [c @ x @ (-c) for x in gamma]
    projected = prior_canary.sextic.projected_actions(gamma, c, metric, dual)
    old_actions = {ext: [[(a, alpha, prior_canary.old.gaussian(value))
                          for a, alpha, value in row] for row in rows]
                   for ext, rows in projected.items()}
    bindings = {Path(__file__), Path(prior_canary.__file__), MANIFEST, SCREEN,
                OLD_FIT, NEW_FIT, PHASE,
                Path(prior_canary.source_ops.__file__),
                Path(prior_canary.filtered.__file__),
                Path(prior_canary.old.__file__),
                Path(prior_canary.lowering.__file__),
                Path(prior_canary.sextic.__file__),
                Path(prior_canary.jet.__file__),
                Path(prior_canary.scalar.__file__),
                Path(prior_canary.adapter.__file__),
                Path(prior_canary.cd.__file__)}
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
            records = prior_canary.source_ops.combine(records, chosen)
            assert all(item[3] == 1 for row in records for item in row)
            exts = list(itertools.combinations(
                range(9), prior_canary.lowering.LENGTHS[family]))
            transform = {ext: prior_canary.old.vector_transport(ext, branch)
                         for ext in exts}
            source, bound, included = prior_canary.filtered.filtered_exact_source(
                records, exts, transform, spinor, allowed)
            count = prior_canary.forward(source, old_actions, keys, masks, output)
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
    records = prior_canary.source_ops.combine(records, chosen)
    exts = [(i,) for i in range(9)]
    transform = {ext: {2+axis: coefficient
                       for axis, coefficient in
                       prior_canary.adapter.vector_numerators(ext[0])}
                 for ext in exts}
    source, bound, included = prior_canary.filtered.filtered_exact_source(
        records, exts, transform, spinor, allowed)
    actions = {}
    for axis in range(2, 11):
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        raw[axis] = c.astype(complex)
        projected, _ = prior_canary.jet.project(raw, dual, metric)
        actions[axis] = [[(a, alpha,
                           prior_canary.old.gaussian(
                               complex(projected[a][alpha,beta])))
                          for a in range(11) for alpha in range(32)
                          if projected[a][alpha,beta]] for beta in range(32)]
    count = prior_canary.forward(source, actions, keys, masks, output)
    groups.append([5, 'vector9', len(chosen), len(source), included, count, bound])
    print('VECTOR', len(chosen), len(source), count, flush=True)
    assert seen == set(abstract), sorted(set(abstract)-seen)
    residual = []
    for key in sorted(keys):
        re = output[key][0] + common*baseline[key][0]
        im = output[key][1] + common*baseline[key][1]
        if re or im:
            residual.append([*key, re, im])
    report = {
        'schema': 'coupled-vector-320-t4-s3-grade5-disjoint96-direct-v1',
        'passed': True,
        'target_keys': len(keys),
        'source_terms': len(abstract),
        'integer_source_multiplier': common,
        'exact_zero': not residual,
        'nonzero_target_keys': len(residual),
        'first_nonzero': residual[:8],
        'groups': groups,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': ('Direct-source disjoint 96-key selected grade-five holdout '
                     'for original defect plus old k5 and new k5/k6 terms. '
                     'Old k4 terms cannot reach radical grade five. This is '
                     'not a full selected or full-target replay.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'exact_zero': not residual, 'nonzero': len(residual),
                      'groups': len(groups)}), flush=True)


if __name__ == '__main__':
    main()
