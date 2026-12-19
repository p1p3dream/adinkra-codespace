#!/usr/bin/env python3
"""Old theta-ten k3 images on a deterministic 1/256 grade-two spill sample."""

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
DEFECT = BASE/'coupled_vector_320_t4_s1_grade2_full_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def probe_selected(a, alpha, mask):
    x = (mask*0x9e3779b97f4a7c15+(a*32+alpha+1)*0xbf58476d1ce4e5b9) & sextic.MASK64
    x ^= x >> 30
    x = x*0xbf58476d1ce4e5b9 & sextic.MASK64
    x ^= x >> 27
    x = x*0x94d049bb133111eb & sextic.MASK64
    x ^= x >> 31
    return x % 256 == 0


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
    defect = json.loads(DEFECT.read_text())
    assert defect['passed'] and defect['nonzero_full_grade2_residual_keys'] == 2355840
    defect_path = ROOT/defect['payload']
    assert sha(defect_path) == defect['payload_sha256']
    start, stop = receipt['copies'][0], receipt['copies'][-1]+1
    assert receipt['copies'] == list(range(start, stop))
    stem = f'coupled_vector_320_t4_s1_grade2_old_k3_{label}_{start}_{stop}_probe_v1'
    out = BASE/f'{stem}.json'
    binary = BASE/f'{stem}.json.gz'
    assert not out.exists() and not binary.exists()
    with gzip.open(payload_path, 'rt') as handle:
        abstract = json.load(handle)['rows']
    with gzip.open(defect_path, 'rt') as handle:
        defect_rows = json.load(handle)['rows']
    keys = {(a, alpha, mask) for a, alpha, mask, _, _ in defect_rows
            if probe_selected(a, alpha, mask)}
    assert len(keys) == 9105
    assert all(sextic.selected(*key) for key in keys)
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
    columns = []
    stats = []
    for branch in branches:
        transformed = {ext: prior.vector_transport(ext, branch) for ext in exts}
        for j, copy in enumerate(receipt['copies']):
            records = [row[j] for row in abstract]
            assembly = bound.source_bound(records, branch, 10, max_spin)
            source = filtered.filtered_source(records, exts, transformed, spinor, allowed)
            target_bound = sum(bound.norm(value) for value in source.values())*max_action
            assert target_bound < 2**53
            image = screen.image(source, actions, keys, masks)
            columns.append({'k': 3, 'branch': branch, 'copy': copy,
                            'rows': [[a, alpha, mask, pair[0], pair[1]]
                                     for (a, alpha, mask), pair in sorted(image.items())]})
            stats.append({'branch': branch, 'copy': copy,
                          'filtered_source_support': len(source),
                          'selected_image_support': len(image),
                          'source_assembly_L1_bound': assembly['source_L1_accumulation_bound'],
                          'target_intermediate_L1_bound': target_bound})
            print('image', branch, copy, len(source), len(image), flush=True)
    with binary.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s1-grade2-old-k3-probe-payload-v1',
                                 'columns': columns}, separators=(',', ':')).encode())
    report = {'schema': 'coupled-vector-320-t4-s1-grade2-old-k3-probe-v1',
              'passed': True, 'radical_degree': 3, 'external_type': label,
              'copies': receipt['copies'], 'branches': list(branches),
              'probe_modulus': 256, 'selected_target_keys': len(keys),
              'allowed_source_masks': len(allowed), 'stats': stats,
              'payload': str(binary.relative_to(ROOT)),
              'payload_sha256': sha(binary),
              'bindings': {str(path.relative_to(ROOT)): sha(path)
                           for path in (receipt_path, payload_path, DEFECT,
                                        defect_path, phase_path, Path(__file__))},
              'boundary': 'Necessary 1/256 probe on nonzero full grade-two spill rows only. Other rows, lower-grade guards, vector channels, full correction and irreducibility remain open.'}
    out.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(out.relative_to(ROOT)), 'sha256': sha(out),
                      'columns': len(columns), 'payload_bytes': binary.stat().st_size}), flush=True)


if __name__ == '__main__':
    main()
