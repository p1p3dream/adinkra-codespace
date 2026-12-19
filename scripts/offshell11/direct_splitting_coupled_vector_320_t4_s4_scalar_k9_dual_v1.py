#!/usr/bin/env python3
"""Test both scalar null-leg theta-ten k9 channels on the old-only dual."""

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
import direct_splitting_fourform330_theta12_first_lift_compact_reconstruct_v1 as compact
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
HIGHEST = BASE / 'theta12_scalar_target_theta10_j9_swap_v1.json'
DUAL = BASE / 'coupled_vector_320_t4_s4_old_joint_nogo_v1.json'
OUT = BASE / 'coupled_vector_320_t4_s4_scalar_k9_dual_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def norm(value):
    re, im = old.gaussian(value)
    return abs(re) + abs(im)


def main():
    assert not OUT.exists()
    highest = json.loads(HIGHEST.read_text())
    dual = json.loads(DUAL.read_text())
    assert highest['passed'] and dual['passed']
    assert highest['target_theta_degree'] == 10 and highest['radical_degree'] == 9
    basis_path = ROOT / highest['basis_binary']
    assert sha(basis_path) == highest['basis_binary_sha256']
    data = compact.read_compact(basis_path)
    assert data['nullity'] == 1 and data['degree'] == 10 and data['k'] == 9
    columns = compact.columns_at_weight(10, 9, (0, 0, 0, 0))
    vector = data['vectors'][0]
    assert len(columns) == len(vector) == highest['weight_columns']
    records = [[list(rad), list(act), coefficient, 1]
               for (rad, act), coefficient in zip(columns, vector) if coefficient]
    assert len(records) == highest['abstract_basis_support']
    rows = dual['exact_dual_rows']
    keys = {(a, alpha, mask) for a, alpha, mask, _, _ in rows}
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
    for leg in (0, 1):
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        raw[leg] = c.astype(complex)
        projected, _ = jet.project(raw, dual_gamma, metric)
        actions[leg] = [[(a, alpha, complex(projected[a][alpha, beta]))
                         for a in range(11) for alpha in range(32)
                         if projected[a][alpha, beta]] for beta in range(32)]
    max_action = max(norm(value) for rows_by_beta in actions.values()
                     for row in rows_by_beta for _, _, value in row)
    results = []
    for leg in (0, 1):
        source = filtered.filtered_source([records], [()], {(): {leg: 1}},
                                          spinor, allowed)
        bound = sum(norm(value) for value in source.values()) * max_action
        assert bound < 2**53
        image = screen.image(source, actions, keys, masks)
        response = sum(weight * image.get((a, alpha, mask), (0, 0))[component]
                       for a, alpha, mask, component, weight in rows)
        results.append({'null_leg': leg, 'filtered_source_support': len(source),
                        'selected_image_support': len(image),
                        'target_intermediate_L1_bound': bound,
                        'exact_dual_response': response})
    report = {'schema': 'coupled-vector-320-t4-s4-scalar-k9-dual-v1',
              'passed': True, 'source_radical_grade': 9,
              'abstract_seed_support': len(records),
              'dual_rows': len(rows), 'allowed_source_masks': len(allowed),
              'results': results,
              'any_nonzero_response': any(x['exact_dual_response'] for x in results),
              'bindings': {str(path.relative_to(ROOT)): sha(path)
                           for path in (HIGHEST, basis_path, DUAL, phase_path,
                                        Path(__file__))},
              'boundary': 'The two scalar null-leg vector-parent theta-ten k9 columns are tested only on the old-only 29-row dual. A nonzero response removes this particular old-only obstruction, not the complete fourth-order defect or irreducibility. Other vector source channels remain untested.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'results': results}, sort_keys=True))


if __name__ == '__main__':
    main()
