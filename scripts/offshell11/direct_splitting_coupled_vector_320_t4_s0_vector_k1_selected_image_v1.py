#!/usr/bin/env python3
"""Two k1 vector-parent columns on the complete old-only selected row union."""

import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_third_old_theta8_k2k3_selected_batch_v1 as filtered
import direct_splitting_coupled_vector_320_t4_s0_old_joint_screen_v1 as oldscreen
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta8_selected_image as screen
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_type768_physical_source as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
DEFECT = BASE/'coupled_vector_320_t4_s0_grade012_joint_full_v1.json'
OLD_SCREEN = BASE/'coupled_vector_320_t4_s0_old_joint_screen_v1.json'
DESCENT = BASE/'coupled_vector_320_theta10_vector_descent_k1_v1.json'
OUT = BASE/'coupled_vector_320_t4_s0_vector_k1_selected_image_v1.json'
PAYLOAD = OUT.with_suffix('.json.gz')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def norm(value):
    re, im = old.gaussian(value)
    return abs(re)+abs(im)


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    old_receipt = json.loads(OLD_SCREEN.read_text())
    assert old_receipt['passed'] and old_receipt['old_source_channels'] == 142
    defect_receipt = json.loads(DEFECT.read_text())
    assert defect_receipt['passed']
    defect_path = ROOT/defect_receipt['payload']
    assert sha(defect_path) == defect_receipt['payload_sha256']
    with gzip.open(defect_path, 'rt') as handle:
        defect_rows = json.load(handle)['rows']
    keys = {(a, alpha, mask) for a, alpha, mask, _, _ in defect_rows
            if oldscreen.sextic.selected(a, alpha, mask)}
    image_bindings = []
    for path in oldscreen.image_receipts():
        receipt = json.loads(path.read_text())
        assert receipt['passed']
        payload = ROOT/receipt['payload']
        assert sha(payload) == receipt['payload_sha256']
        with gzip.open(payload, 'rt') as handle:
            batch = json.load(handle)['columns']
        keys.update((a, alpha, mask)
                    for item in batch for a, alpha, mask, _, _ in item['rows'])
        image_bindings.extend((path, payload))
    assert len(keys) == old_receipt['selected_union_keys']
    masks = {mask for _, _, mask in keys}
    allowed = {mask | (1 << beta) for mask in masks
               for beta in range(32) if not mask >> beta & 1
               and ((mask | (1 << beta)) & 0xffff).bit_count() == 1}
    descent = json.loads(DESCENT.read_text())
    assert descent['passed'] and descent['copies'] == 2
    descent_path = ROOT/descent['payload']
    assert sha(descent_path) == descent['payload_sha256']
    with gzip.open(descent_path, 'rt') as handle:
        abstract = json.load(handle)['rows']
    phase_path = ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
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
    columns = []
    stats = []
    for copy in range(2):
        records = [row[copy] for row in abstract]
        source = filtered.filtered_source(records, exts, transformed,
                                          spinor, allowed)
        bound = sum(norm(value) for value in source.values())*max_action
        assert bound < 2**53
        image = screen.image(source, actions, keys, masks)
        columns.append({'k': 1, 'branch': 'vector9', 'copy': copy,
                        'rows': [[a, alpha, mask, re, im]
                                 for (a, alpha, mask), (re, im) in sorted(image.items())]})
        stats.append({'copy': copy, 'filtered_source_support': len(source),
                      'selected_image_support': len(image),
                      'target_intermediate_L1_bound': bound})
        print('image', copy, len(source), len(image), flush=True)
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s0-vector-k1-selected-image-payload-v1',
                                 'columns': columns}, separators=(',', ':')).encode())
    bindings = [OLD_SCREEN, DEFECT, defect_path, DESCENT, descent_path,
                phase_path, Path(__file__)]+image_bindings
    report = {'schema': 'coupled-vector-320-t4-s0-vector-k1-selected-image-v1',
              'passed': True, 'selected_union_keys': len(keys),
              'allowed_source_masks': len(allowed), 'stats': stats,
              'payload': str(PAYLOAD.relative_to(ROOT)),
              'payload_sha256': sha(PAYLOAD),
              'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
              'boundary': 'Two vector9 k1 columns on the old-only selected row union. Joint solvability, full target replay and other fourth coefficients remain open.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'payload_bytes': PAYLOAD.stat().st_size}), flush=True)


if __name__ == '__main__':
    main()
