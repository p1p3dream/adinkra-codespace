#!/usr/bin/env python3
"""Batched k3 grade-two old-parent images for fixed-null fourth repair."""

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
DEFECT = BASE/'coupled_vector_320_t4_s0_grade012_joint_full_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('transport_receipt')
    args = parser.parse_args()
    receipt_path = Path(args.transport_receipt).resolve()
    receipt = json.loads(receipt_path.read_text())
    assert receipt['passed']
    k, label = receipt['radical_degree'], receipt['external_type']
    assert k == 3 and label in ('84', '126')
    payload_path = ROOT/receipt['payload']
    assert sha(payload_path) == receipt['payload_sha256']
    defect = json.loads(DEFECT.read_text())
    assert defect['passed']
    defect_path = ROOT/defect['payload']
    assert sha(defect_path) == defect['payload_sha256']
    if k == 3 and label in ('84', '126'):
        start, stop = receipt['copies'][0], receipt['copies'][-1]+1
        assert receipt['copies'] == list(range(start, stop))
        stem = f'coupled_vector_320_t4_s0_old_grade2_image_k{k}_{label}_{start}_{stop}_v2'
    else:
        raise AssertionError('batched k3 image only')
    out = BASE/f'{stem}.json'
    binary = BASE/f'{stem}.json.gz'
    assert not out.exists() and not binary.exists()
    with gzip.open(payload_path, 'rt') as handle:
        abstract = json.load(handle)['rows']
    with gzip.open(defect_path, 'rt') as handle:
        defect_rows = json.load(handle)['rows']
    keys = {(a, alpha, mask) for a, alpha, mask, _, _ in defect_rows
            if (mask & 0xffff).bit_count() == 2
            and sextic.selected(a, alpha, mask)}
    assert keys
    masks = {mask for _, _, mask in keys}
    allowed = {mask | (1 << beta) for mask in masks
               for beta in range(32) if not mask >> beta & 1
               and ((mask | (1 << beta)) & 0xffff).bit_count() == k}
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
    columns = []
    stats = []
    for branch in branches:
        transformed = {ext: prior.vector_transport(ext, branch) for ext in exts}
        for j, copy in enumerate(receipt['copies']):
            records = [row[j] for row in abstract]
            assembly = bound.source_bound(records, branch, 10, max_spin)
            source = filtered.filtered_source(records, exts, transformed, spinor, allowed)
            source_l1 = sum(bound.norm(value) for value in source.values())
            target_bound = source_l1*max_action
            assert target_bound < 2**53
            image = screen.image(source, actions, keys, masks)
            columns.append({'k': k, 'branch': branch, 'copy': copy,
                            'rows': [[a, alpha, mask, pair[0], pair[1]]
                                     for (a, alpha, mask), pair in sorted(image.items())]})
            stats.append({'branch': branch, 'copy': copy,
                          'filtered_source_support': len(source),
                          'selected_image_support': len(image),
                          'source_assembly_L1_bound': assembly['source_L1_accumulation_bound'],
                          'target_intermediate_L1_bound': target_bound})
            print('image', k, branch, copy, len(source), len(image), flush=True)
    with binary.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s0-old-grade2-image-payload-v2',
                                 'columns': columns}, separators=(',', ':')).encode())
    report = {'schema': 'coupled-vector-320-t4-s0-old-grade2-image-batch-v2',
              'passed': True, 'radical_degree': k, 'external_type': label,
              'copies': receipt['copies'], 'branches': list(branches),
              'selected_target_keys': len(keys), 'allowed_source_masks': len(allowed),
              'stats': stats, 'payload': str(binary.relative_to(ROOT)),
              'payload_sha256': sha(binary),
              'bindings': {str(path.relative_to(ROOT)): sha(path)
                           for path in (receipt_path, payload_path, DEFECT, defect_path,
                                        phase_path, Path(__file__))},
              'boundary': 'Exact-representable old-parent image on sampled grade-two residual rows after the second fixed-null repair. Grades zero and one must remain clear; grade-three spill, vector channels and full correction remain open.'}
    out.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(out.relative_to(ROOT)), 'sha256': sha(out),
                      'columns': len(columns), 'payload_bytes': binary.stat().st_size}))


if __name__ == '__main__':
    main()
