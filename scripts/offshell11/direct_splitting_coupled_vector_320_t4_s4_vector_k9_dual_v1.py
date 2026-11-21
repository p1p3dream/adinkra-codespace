#!/usr/bin/env python3
"""Test theta-ten k9 vector9 channels on the old-only fourth-order dual."""

import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_third_old_theta8_k2k3_selected_batch_v1 as filtered
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta8_selected_image as screen
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_type768_physical_source as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
DESCENT = BASE / 'coupled_vector_320_theta10_vector_descent_k9_v1.json'
DUAL = BASE / 'coupled_vector_320_t4_s4_old_joint_nogo_v1.json'
OUT = BASE / 'coupled_vector_320_t4_s4_vector_k9_dual_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def norm(value):
    re, im = old.gaussian(value)
    return abs(re) + abs(im)


def main():
    assert not OUT.exists()
    descent = json.loads(DESCENT.read_text())
    dual = json.loads(DUAL.read_text())
    assert descent['passed'] and dual['passed'] and descent['copies'] == 2
    payload_path = ROOT / descent['payload']
    assert sha(payload_path) == descent['payload_sha256']
    with gzip.open(payload_path, 'rt') as handle:
        abstract = json.load(handle)['rows']
    assert len(abstract) == 9
    dual_rows = dual['exact_dual_rows']
    keys = {(a, alpha, mask) for a, alpha, mask, _, _ in dual_rows}
    masks = {mask for _, _, mask in keys}
    allowed = {mask | (1 << beta) for mask in masks
               for beta in range(32) if not mask >> beta & 1
               and ((mask | (1 << beta)) & 0xffff).bit_count() == 9}
    phase_path = ROOT / 'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    actions = {}
    for axis in range(2, 11):
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        raw[axis] = c.astype(complex)
        projected, _ = jet.project(raw, dual_gamma, metric)
        actions[axis] = [[(a, alpha, complex(projected[a][alpha, beta]))
                          for a in range(11) for alpha in range(32)
                          if projected[a][alpha, beta]] for beta in range(32)]
    max_action = max(norm(value) for rows_by_beta in actions.values()
                     for row in rows_by_beta for _, _, value in row)
    exts = [(i,) for i in range(9)]
    transformed = {ext: {2+axis: coefficient
                         for axis, coefficient in adapter.vector_numerators(ext[0])}
                   for ext in exts}
    results = []
    for copy in range(2):
        records = [row[copy] for row in abstract]
        source = filtered.filtered_source(records, exts, transformed,
                                          spinor, allowed)
        bound = sum(norm(value) for value in source.values()) * max_action
        assert bound < 2**53
        image = screen.image(source, actions, keys, masks)
        response = sum(weight * image.get((a, alpha, mask), (0, 0))[component]
                       for a, alpha, mask, component, weight in dual_rows)
        results.append({'copy': copy, 'filtered_source_support': len(source),
                        'selected_image_support': len(image),
                        'target_intermediate_L1_bound': bound,
                        'exact_dual_response': response})
    report = {'schema': 'coupled-vector-320-t4-s4-vector-k9-dual-v1',
              'passed': True, 'source_radical_grade': 9,
              'dual_rows': len(dual_rows), 'allowed_source_masks': len(allowed),
              'results': results,
              'any_nonzero_response': any(x['exact_dual_response'] for x in results),
              'bindings': {str(path.relative_to(ROOT)): sha(path)
                           for path in (DESCENT, payload_path, DUAL, phase_path,
                                        Path(__file__))},
              'boundary': 'The two vector9 theta-ten k9 columns are tested only on the old-only 29-row dual. A nonzero response removes this particular obstruction, not the complete fourth-order defect or irreducibility. Other vector source grades remain untested.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'results': results}, sort_keys=True), flush=True)


if __name__ == '__main__':
    main()
