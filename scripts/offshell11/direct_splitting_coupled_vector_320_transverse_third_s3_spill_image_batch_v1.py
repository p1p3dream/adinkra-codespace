#!/usr/bin/env python3
"""Exact old theta8 image on the selected correction's full spill support."""

import argparse
import gzip
import hashlib
import itertools
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_third_old_theta8_k2k3_selected_batch_v1 as prior_batch
import direct_splitting_coupled_vector_320_theta2_third_source_integer_bound_v1 as bound
import direct_splitting_fourform330_d1_320_theta4_image as prior
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_theta8_selected_image as screen
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
DEFECT = BASE / 'coupled_vector_320_transverse_third_s3_full_residual_v2.json.gz'
BOUND = BASE / 'coupled_vector_320_transverse_third_s3_full_residual_v2.json'
SWAP8 = BASE / 'coupled_vector_320_transverse_theta8_k8_transport_swap_v1.json'
SWAP67 = BASE / 'coupled_vector_320_transverse_theta8_highgrade_transport_swap_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('receipt', help='Complete grade-zero or grade-one theta8 transport receipt')
    args = parser.parse_args()
    path = Path(args.receipt).resolve()
    item = json.loads(path.read_text())
    assert item['passed'] and not item.get('skipped_by_structural_support')
    low, label = item['k'], item['label']
    assert low in (0, 1) and label in ('36', '84', '126')
    high = 8-low
    swap_receipt = SWAP8 if high == 8 else SWAP67
    swap = json.loads(swap_receipt.read_text())
    assert swap['passed']
    family = next(x for x in swap['families']
                  if x['source_radical_degree'] == low and x['external_type'] == label)
    assert any(x['receipt'] == str(path.relative_to(ROOT)) and x['copies'] == item['copies']
               for x in family['lowering_receipts'])
    binary = ROOT/item['payload']
    assert sha(binary) == item['payload_sha256']
    stem = 'coupled_transverse_third_s3_spill_selected_'+path.stem
    out = BASE/f'{stem}.json'
    payload_path = BASE/f'{stem}.json.gz'
    assert not out.exists() and not payload_path.exists()
    with gzip.open(binary, 'rt') as handle:
        rows = json.load(handle)['rows']
    assert rows and len(rows[0]) == len(item['copies'])
    with gzip.open(DEFECT, 'rt') as handle:
        defect = json.load(handle)
    keys = {(a, alpha, mask) for a, alpha, mask, _, _ in defect['rows']}
    assert keys and all((mask & 0xffff).bit_count() == 7
                        for _, _, mask in keys)
    masks = {mask for _, _, mask in keys}
    allowed = {mask | (1 << beta) for mask in masks
               for beta in range(32) if not(mask >> beta & 1)
               and ((mask | (1 << beta)) & 0xffff).bit_count() == high}
    phase = json.loads((ROOT/'docs/11d-offshell-work/P06/'
                        'actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())[
                        'abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = prior.spinor_maps(g, c, phase, cd.charge_dual())
    max_spin = max(bound.norm(complex(*coefficient))
                   for block in spinor for _, coefficient in block)
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    actions = sextic.projected_actions(gamma, c, metric, dual_gamma)
    max_action = max(bound.norm(z) for ext in actions.values() for beta in ext
                     for _, _, z in beta)
    exts = list(itertools.combinations(range(9), lowering.LENGTHS[label]))
    branches = ('84p', '84n') if label == '84' else (label,)
    records = []
    stats = []
    for branch in branches:
        transformed = {ext: prior.vector_transport(ext, branch) for ext in exts}
        for j, copy in enumerate(item['copies']):
            abstract = [[[active, radical, value, denominator]
                         for radical, active, value, denominator in row[j]]
                        for row in rows]
            assembly = bound.source_bound(abstract, branch, 8, max_spin)
            source = prior_batch.filtered_source(abstract, exts, transformed,
                                                 spinor, allowed)
            source_l1 = sum(bound.norm(z) for z in source.values())
            target_bound = source_l1*max_action
            assert target_bound < 2**53
            column = screen.image(source, actions, keys, masks)
            records.append({'k': high, 'branch': branch, 'copy': copy,
                            'rows': [[a, alpha, mask, re, im]
                                     for (a, alpha, mask), (re, im) in sorted(column.items())]})
            stats.append({'branch': branch, 'copy': copy,
                          'filtered_source_support': len(source),
                          'selected_image_support': len(column),
                          'source_assembly_L1_bound': assembly['source_L1_accumulation_bound'],
                          'actual_filtered_source_L1': source_l1,
                          'target_intermediate_L1_bound': target_bound})
            print(high, branch, copy, len(source), len(column), flush=True)
    encoded = json.dumps({'schema': 'coupled-transverse-third-s3-selected-old-image-payload-v1',
                          'columns': records}, separators=(',', ':')).encode()
    with payload_path.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(encoded)
    report = {
        'schema': 'direct-splitting-coupled-vector-320-transverse-third-s3-spill-image-batch-v1',
        'passed': True,
        'source_radical_degree': high,
        'external_type': label,
        'copies': item['copies'],
        'branches': list(branches),
        'selected_target_keys': len(keys),
        'allowed_source_masks': len(allowed),
        'stats': stats,
        'payload': str(payload_path.relative_to(ROOT)),
        'payload_sha256': sha(payload_path),
        'bindings': {str(p.relative_to(ROOT)): sha(p) for p in
                     (path, binary, DEFECT, BOUND, swap_receipt, Path(__file__))},
        'boundary': ('Exact-representable image on the full grade-seven spill '
                     'support for one k7 or k8 batch. A combined correction '
                     'solve and full replay remain separate.'),
    }
    out.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(out.relative_to(ROOT)), 'sha256': sha(out),
                      'payload_bytes': payload_path.stat().st_size}))


if __name__ == '__main__':
    main()
