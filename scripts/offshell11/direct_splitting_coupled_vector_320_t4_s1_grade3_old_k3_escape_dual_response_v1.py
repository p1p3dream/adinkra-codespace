#!/usr/bin/env python3
"""Evaluate old k3 channels against the second grade-three dual."""

import argparse
import gzip
import hashlib
import itertools
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_third_old_theta8_k2k3_selected_batch_v1 as filtered
import direct_splitting_coupled_vector_320_theta2_third_source_integer_bound_v1 as bound
import direct_splitting_fourform330_d1_320_theta4_image as prior
import direct_splitting_fourform330_d1_320_theta4_lowering as lower
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_theta8_selected_image as screen
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
DUAL = BASE/'coupled_vector_320_t4_s1_grade3_old84_escape_dual_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('transport_receipt')
    args = parser.parse_args()
    receipt_path = Path(args.transport_receipt).resolve()
    receipt = json.loads(receipt_path.read_text())
    assert receipt['passed'] and receipt['radical_degree'] == 3
    label = receipt['external_type']
    assert label in ('36', '84', '126')
    payload_path = ROOT/receipt['payload']
    assert sha(payload_path) == receipt['payload_sha256']
    dual = json.loads(DUAL.read_text())
    assert dual['passed'] and dual['exact_zero_old84_responses'] == 64
    assert dual['exact_zero_k3_escape_response']
    assert dual['exact_original_residual_response'] != 0
    terms = dual['dual_terms']
    weights = {(a, alpha, mask, component): weight
               for a, alpha, mask, component, weight in terms}
    assert len(weights) == len(terms) == 43
    keys = {(a, alpha, mask) for a, alpha, mask, _, _ in terms}
    masks = {mask for _, _, mask in keys}
    allowed = {mask | (1 << beta) for mask in masks
               for beta in range(32) if not mask >> beta & 1
               and ((mask | (1 << beta)) & 0xffff).bit_count() == 3}
    phase_path = ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = prior.spinor_maps(g, c, phase, cd.charge_dual())
    max_spin = max(bound.norm(complex(*value)) for block in spinor for _, value in block)
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    actions = sextic.projected_actions(gamma, c, metric, dual_gamma)
    max_action = max(bound.norm(value) for rows in actions.values()
                     for row in rows for _, _, value in row)
    exts = list(itertools.combinations(range(9), lower.LENGTHS[label]))
    branches = ('84p', '84n') if label == '84' else (label,)
    with gzip.open(payload_path, 'rt') as handle:
        abstract = json.load(handle)['rows']
    start, stop = receipt['copies'][0], receipt['copies'][-1]+1
    stem = f'coupled_vector_320_t4_s1_grade3_old_k3_{label}_{start}_{stop}_escape_dual_v1'
    out = BASE/f'{stem}.json'
    assert not out.exists()
    responses = []
    for branch in branches:
        transformed = {ext: prior.vector_transport(ext, branch) for ext in exts}
        for j, copy in enumerate(receipt['copies']):
            records = [row[j] for row in abstract]
            assembly = bound.source_bound(records, branch, 10, max_spin)
            source = filtered.filtered_source(records, exts, transformed, spinor, allowed)
            target_bound = sum(bound.norm(value) for value in source.values())*max_action
            assert target_bound < 2**53
            image = screen.image(source, actions, keys, masks)
            response = sum(weight*image.get((a, alpha, mask), (0, 0))[component]
                           for (a, alpha, mask, component), weight in weights.items())
            responses.append({'branch': branch, 'copy': copy, 'response': response,
                              'filtered_source_support': len(source),
                              'dual_image_support': len(image),
                              'source_assembly_L1_bound': assembly['source_L1_accumulation_bound'],
                              'target_intermediate_L1_bound': target_bound})
            print('dual', branch, copy, response, flush=True)
    report = {'schema': 'coupled-vector-320-t4-s1-grade3-old-k3-escape-dual-response-v1',
              'passed': True, 'external_type': label, 'copies': receipt['copies'],
              'dual_terms': len(terms), 'responses': responses,
              'all_dual_responses_zero': all(item['response'] == 0 for item in responses),
              'bindings': {str(path.relative_to(ROOT)): sha(path)
                           for path in (receipt_path, payload_path, DUAL, phase_path,
                                        Path(__file__))},
              'boundary': 'Second exact selected-row functional on k3 images after one full-grade-two null escape. A nonzero response does not imply a grade-two-preserving correction. The full k3 nullspace and k2 ambiguity remain separate.'}
    out.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(out.relative_to(ROOT)), 'sha256': sha(out),
                      'zero': report['all_dual_responses_zero']}), flush=True)


if __name__ == '__main__':
    main()
