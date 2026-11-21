#!/usr/bin/env python3
"""Independent direct-source canary on 256 additional s3 grade-four rows."""

import gzip
import hashlib
import itertools
import random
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
SCREEN = BASE/'coupled_vector_320_t4_s3_on_s1_channel_screen_v1.json'
FIT = BASE/'coupled_vector_320_t4_s3_reused96_k5_exact_v1.json'
DEFECT = BASE/'coupled_vector_320_t4_s3_selected_defect_v1.json'
INITIAL = BASE/'coupled_vector_320_t4_s3_grade34_full_selected_candidate_v1.json'
HOLDOUT = BASE/'coupled_vector_320_t4_s3_grade4_reused96_holdout_residual_v1.json'
GUARD = BASE/'coupled_vector_320_t4_s3_prior_guard96_manifest_v1.json'
K4_SCALAR = BASE/'coupled_vector_320_theta10_highest_k4_scalar_v1.json'
OUT = BASE/'coupled_vector_320_t4_s3_extra256_direct_source_canary_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def holdout_keys(defect, bindings):
    initial = json.loads(INITIAL.read_text())
    holdout = json.loads(HOLDOUT.read_text())
    guard = json.loads(GUARD.read_text())
    assert initial['passed'] and holdout['passed'] and guard['passed']
    prior = ({tuple(row[:3]) for row in initial['first_nonzero']} |
             {tuple(row[:3]) for row in holdout['residual_rows']} |
             {tuple(row) for row in guard['keys']})
    assert len(prior) == 200
    payload = ROOT/defect['payload']
    assert sha(payload) == defect['payload_sha256']
    bindings.update((DEFECT, payload, INITIAL, HOLDOUT, GUARD))
    with gzip.open(payload, 'rt') as handle:
        rows = json.load(handle)['rows']
    eligible = [row for row in rows
                if (row[2] & 0xffff).bit_count() == 4
                and tuple(row[:3]) not in prior]
    assert len(eligible) == 357058 - len(prior &
        {tuple(row[:3]) for row in rows if (row[2] & 0xffff).bit_count() == 4})
    chosen = random.Random(20261105).sample(eligible, 256)
    keys = {tuple(row[:3]) for row in chosen}
    assert len(keys) == 256 and not keys & prior
    baseline = {tuple(row[:3]): tuple(row[3:]) for row in chosen}
    return keys, baseline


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
    prefix = 's1'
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
    screen = json.loads(SCREEN.read_text())
    fit = json.loads(FIT.read_text())
    defect = json.loads(DEFECT.read_text())
    assert screen['passed'] and screen['tested_projection_zero']
    assert fit['passed'] and fit['exact_zero'] and fit['nonzero_terms'] == 52
    assert defect['passed'] and defect['selected_nonzero_target_keys'] == 1027814
    coefficients = {term['label']: Fraction(*term['coefficient'])
                    for term in screen['nonzero_terms']}
    assert len(coefficients) == 29
    for term in fit['terms']:
        label = term['label']
        assert label not in coefficients
        coefficients[label] = Fraction(*term['abstract_source_coefficient'])
    assert len(coefficients) == 81
    common = screen['common_integer_multiplier'] * fit['common_integer_image_multiplier']
    bindings = {Path(__file__), SCREEN, FIT, K4_SCALAR,
                Path(exact_source.__file__), Path(filtered.__file__),
                Path(probe.__file__), Path(jet.__file__)}
    keys, baseline = holdout_keys(defect, bindings)
    assert len(keys) == 256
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
    for k, branch, groups in (
        (4, '84p', ((0, 3), (3, 8), (8, 12), (12, 16),
                    (16, 20), (20, 24), (24, 28), (28, 32))),
        (5, '36', ((0, 1), (1, 4), (4, 8), (8, 12),
                   (12, 16), (16, 20), (20, 24))),
        (5, '126', ((0, 1), (1, 3), (3, 6), (6, 8), (8, 10),
                    (10, 12), (12, 14), (14, 16), (16, 18), (18, 20),
                    (20, 22), (22, 24), (24, 26), (26, 28), (28, 30),
                    (30, 32), (32, 34), (34, 36), (36, 38))),
    ):
        for start, stop in groups:
            stats.append(old_group(k, branch, start, stop, coefficients, common,
                                   spinor, old_actions, allowed, keys, masks,
                                   out, bindings))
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
    residual = []
    for key in sorted(keys):
        value = (out[key][0]+common*baseline[key][0],
                 out[key][1]+common*baseline[key][1])
        if any(value):
            residual.append([*key, *value])
    report = {
        'schema': 'coupled-vector-320-t4-s3-extra256-direct-source-canary-v1',
        'passed': True, 'exact_zero': not residual,
        'integer_source_multiplier': common, 'target_keys': len(keys), 'keys': [list(key) for key in sorted(keys)],
        'nonzero_target_keys': len(residual), 'residual_rows': residual,
        'first_nonzero': residual[:8],
        'groups': stats,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'Independent filtered direct-source replay of the 81-term s3 candidate on 256 new selected grade-four rows. Other selected rows, full targets, source constraints and irreducibility remain open.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'exact_zero': not residual, 'nonzero': len(residual),
                      'target_keys': len(keys)}), flush=True)


if __name__ == '__main__':
    main()
