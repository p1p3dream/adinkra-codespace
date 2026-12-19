#!/usr/bin/env python3
"""Selected grade-nine old-parent correction images for the pure fourth spill."""

import argparse
import gzip
import hashlib
import itertools
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s4_old_grade8_image_batch_v1 as earlier

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
SPILL = BASE/'coupled_vector_320_t4_s4_grade9_spill_v1.json'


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
    assert k in (9, 10) and label in ('36', '84', '126')
    payload_path = ROOT/receipt['payload']
    assert sha(payload_path) == receipt['payload_sha256']
    spill = json.loads(SPILL.read_text())
    assert spill['passed']
    spill_path = ROOT/spill['payload']
    assert sha(spill_path) == spill['payload_sha256']
    stem = f'coupled_vector_320_t4_s4_old_grade9_image_k{k}_{label}_v1'
    out = BASE/f'{stem}.json'
    binary = BASE/f'{stem}.json.gz'
    assert not out.exists() and not binary.exists()
    with gzip.open(payload_path, 'rt') as handle:
        abstract = json.load(handle)['rows']
    with gzip.open(spill_path, 'rt') as handle:
        spill_rows = json.load(handle)['rows']
    keys = {(a, alpha, mask) for a, alpha, mask, _, _ in spill_rows}
    assert len(keys) == spill['nonzero_selected_grade9_spill_keys']
    masks = {mask for _, _, mask in keys}
    allowed = {mask | (1 << beta) for mask in masks
               for beta in range(32) if not mask >> beta & 1
               and ((mask | (1 << beta)) & 0xffff).bit_count() == k}
    phase_path = ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = earlier.scalar.frame()
    spinor = earlier.prior.spinor_maps(g, c, phase, earlier.cd.charge_dual())
    max_spin = max(earlier.bound.norm(complex(*value)) for block in spinor for _, value in block)
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    actions = earlier.sextic.projected_actions(gamma, c, metric, dual_gamma)
    max_action = max(earlier.bound.norm(value) for rows in actions.values()
                     for row in rows for _, _, value in row)
    exts = list(itertools.combinations(range(9), earlier.lower.LENGTHS[label]))
    branches = ('84p', '84n') if label == '84' else (label,)
    columns = []
    stats = []
    for branch in branches:
        transformed = {ext: earlier.prior.vector_transport(ext, branch) for ext in exts}
        for j, copy in enumerate(receipt['copies']):
            records = [row[j] for row in abstract]
            assembly = earlier.bound.source_bound(records, branch, 10, max_spin)
            source = earlier.filtered.filtered_source(records, exts, transformed, spinor, allowed)
            target_bound = sum(earlier.bound.norm(value) for value in source.values())*max_action
            assert target_bound < 2**53
            image = earlier.screen.image(source, actions, keys, masks)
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
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s4-old-grade9-image-payload-v1',
                                 'columns': columns}, separators=(',', ':')).encode())
    report = {'schema': 'coupled-vector-320-t4-s4-old-grade9-image-batch-v1',
              'passed': True, 'radical_degree': k, 'external_type': label,
              'copies': receipt['copies'], 'branches': list(branches),
              'selected_target_keys': len(keys), 'allowed_source_masks': len(allowed),
              'stats': stats, 'payload': str(binary.relative_to(ROOT)),
              'payload_sha256': sha(binary),
              'bindings': {str(path.relative_to(ROOT)): sha(path)
                           for path in (receipt_path, payload_path, SPILL, spill_path,
                                        phase_path, Path(__file__))},
              'boundary': 'Only selected grade-nine spill rows are evaluated. Adjacent grades, vector sources and complete fourth-order closure remain open.'}
    out.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(out.relative_to(ROOT)), 'sha256': sha(out),
                      'columns': len(columns), 'payload_bytes': binary.stat().st_size}))


if __name__ == '__main__':
    main()
