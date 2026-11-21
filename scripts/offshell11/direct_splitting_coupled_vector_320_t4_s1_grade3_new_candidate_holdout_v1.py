#!/usr/bin/env python3
"""Exact off-sample grade-three guard for the new four-grade correction."""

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

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
SOLUTION = BASE/'coupled_vector_320_t4_s1_grade1234_exact_selected_candidate_v1.json'
GRADE2 = BASE/'coupled_vector_320_t4_s1_grade2_new_candidate_full_guard_v1.json'
BASELINE = BASE/'coupled_vector_320_t4_s1_grade3_full_residual_v1.json'
K2_SCALAR = BASE/'coupled_vector_320_theta10_highest_k2_lowtype_v1.json'
K4_SCALAR = BASE/'coupled_vector_320_theta10_highest_k4_scalar_v1.json'
OUT = BASE/'coupled_vector_320_t4_s1_grade3_new_candidate_holdout_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def holdout_keys(receipt, bindings):
    payload = ROOT/receipt['payload']
    assert sha(payload) == receipt['payload_sha256']
    bindings.update((BASELINE, payload))
    with gzip.open(payload, 'rt') as handle:
        rows = json.load(handle)['rows']
    keys = {tuple(row[:3]) for i, row in enumerate(rows)
            if i % 65536 == 1 and not probe.probe_selected(*row[:3])}
    del rows
    assert 80 <= len(keys) <= 120
    return keys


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
    prefix = 's1' if k == 4 else 's0'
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
        if k == 4:
            scale_path = BASE/f'coupled_vector_320_t4_s1_k4_old_{branch}_copy{copy}_targeted4_v1.json'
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
    guard = json.loads(GRADE2.read_text()) if GRADE2.exists() else None
    baseline = json.loads(BASELINE.read_text())
    assert solution['passed']
    if guard is not None:
        assert guard['passed'] and guard['full_grade2_zero']
    assert baseline['passed'] and baseline['selected_grade3_restriction_matches_prior']
    coefficients = {term['label']: Fraction(*term['coefficient'])
                    for term in solution['nonzero_terms']}
    common = solution['common_integer_multiplier']
    bindings = {Path(__file__), SOLUTION, K2_SCALAR, K4_SCALAR,
                Path(exact_source.__file__), Path(filtered.__file__),
                Path(probe.__file__), Path(jet.__file__)}
    if guard is not None:
        bindings.add(GRADE2)
    keys = holdout_keys(baseline, bindings)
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
    out = defaultdict(lambda: [0, 0])
    stats = []
    stats.append(old_group(2, '84p', 0, 13, coefficients, common, spinor,
                           old_actions, allowed, keys, masks, out, bindings))
    for branch, groups in (('36', ((0, 15),)),
                           ('126', ((0, 5), (5, 10), (10, 15), (15, 20), (20, 23)))):
        for start, stop in groups:
            stats.append(old_group(3, branch, start, stop, coefficients, common,
                                   spinor, old_actions, allowed, keys, masks, out, bindings))
    for start, stop in ((0, 3), (3, 8), (8, 12), (12, 16),
                        (16, 20), (20, 24), (24, 28)):
        stats.append(old_group(4, '84n', start, stop, coefficients, common,
                               spinor, old_actions, allowed, keys, masks, out, bindings))
    for k, path in ((2, K2_SCALAR), (4, K4_SCALAR)):
        high = json.loads(path.read_text())
        if k == 2:
            assert high['passed'] and high['modules']['scalar']['multiplicity'] == 1
            bases = [high['modules']['scalar']['basis'][0]]
        else:
            assert high['passed'] and high['multiplicity'] == 2
            bases = high['basis']
        for copy, seed in enumerate(bases):
            for leg in (0, 1):
                name = (f'vector_k2_scalar_leg{leg}' if k == 2 else
                        f'vector_k4_scalar_copy{copy}_leg{leg}')
                weight = common*coefficients[name]
                assert weight.denominator == 1
                records = [[[radical, active, coefficient*int(weight), 1]
                            for radical, active, coefficient in seed]]
                source, bound, included = filtered.filtered_exact_source(
                    records, [()], {(): {leg: 1}}, spinor, allowed)
                forward = image(out, source, vector_actions, keys, masks)
                stats.append({'k': k, 'branch': 'vector_scalar', 'copy': copy,
                              'leg': leg, 'filtered_source_keys': len(source),
                              'included_abstract_records': included,
                              'source_assembly_L1_bound': bound,
                              'targeted_forward_records': forward})
                print('VECTOR', k, copy, leg, len(source), forward, flush=True)
    residual = [[*key, *out[key]] for key in sorted(keys) if any(out[key])]
    report = {
        'schema': 'coupled-vector-320-t4-s1-grade3-new-candidate-holdout-v1',
        'passed': not residual, 'holdout_grade3_zero': not residual,
        'full_grade2_guard_available': guard is not None,
        'integer_source_multiplier': common, 'holdout_keys': len(keys),
        'nonzero_holdout_keys': len(residual), 'first_nonzero': residual[:8],
        'groups': stats,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'Exact correction image on deterministic off-sample keys drawn from the old full grade-three support. A zero result is only a holdout pass, not a full-target grade-three certificate.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'holdout_zero': not residual, 'nonzero': len(residual)}), flush=True)


if __name__ == '__main__':
    main()
