#!/usr/bin/env python3
"""Add vector k9 columns to the old-only selected fourth-order system."""

import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_third_old_theta8_k2k3_selected_batch_v1 as filtered
import direct_splitting_coupled_vector_320_t4_s4_old_joint_nogo_v1 as nogo
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_theta8_selected_image as screen
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_type768_physical_source as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
DESCENT = BASE / 'coupled_vector_320_theta10_vector_descent_k9_v1.json'
DUAL = BASE / 'coupled_vector_320_t4_s4_old_joint_nogo_v1.json'
DEFECT = BASE / 'coupled_vector_320_t4_s4_selected_defect_merged_v1.json'
OUT = BASE / 'coupled_vector_320_t4_s4_k9_joint_screen_v1.json'
PAYLOAD = OUT.with_suffix('.json.gz')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_column(path):
    receipt = json.loads(path.read_text())
    assert receipt['passed']
    payload_path = ROOT / receipt['payload']
    assert sha(payload_path) == receipt['payload_sha256']
    with gzip.open(payload_path, 'rt') as handle:
        batch = json.load(handle)['columns']
    return batch, payload_path


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    descent = json.loads(DESCENT.read_text())
    old_proof = json.loads(DUAL.read_text())
    defect_receipt = json.loads(DEFECT.read_text())
    assert all(x['passed'] for x in (descent, old_proof, defect_receipt))
    descent_payload = ROOT / descent['payload']
    defect_payload = ROOT / defect_receipt['payload']
    assert sha(descent_payload) == descent['payload_sha256']
    assert sha(defect_payload) == defect_receipt['payload_sha256']
    with gzip.open(descent_payload, 'rt') as handle:
        abstract = json.load(handle)['rows']
    with gzip.open(defect_payload, 'rt') as handle:
        defect = {(a, alpha, mask): (re, im)
                  for a, alpha, mask, re, im in json.load(handle)['rows']}
    old_by_label = {}
    bindings = [DESCENT, descent_payload, DUAL, DEFECT, defect_payload,
                Path(__file__)]
    for path in nogo.image_receipts():
        batch, payload_path = load_column(path)
        for item in batch:
            channel = (item['k'], item['branch'], item['copy'])
            column = old_by_label.setdefault(channel, {})
            rows = {(a, alpha, mask): (re, im)
                    for a, alpha, mask, re, im in item['rows']}
            assert not set(column) & set(rows)
            column.update(rows)
        bindings.extend((path, payload_path))
    old_columns = [old_by_label[key] for key in sorted(old_by_label)]
    assert len(old_columns) == old_proof['old_theta10_source_channels'] == 142
    keys = set(defect)
    for column in old_columns:
        keys.update(column)
    masks = {mask for _, _, mask in keys}
    allowed = {mask | (1 << beta) for mask in masks
               for beta in range(32) if not mask >> beta & 1
               and ((mask | (1 << beta)) & 0xffff).bit_count() == 9}
    phase_path = ROOT / 'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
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
    exts = [(i,) for i in range(9)]
    transformed = {ext: {2+axis: coefficient
                         for axis, coefficient in adapter.vector_numerators(ext[0])}
                   for ext in exts}
    vector_columns = []
    stats = []
    for copy in range(2):
        source = filtered.filtered_source([row[copy] for row in abstract], exts,
                                          transformed, spinor, allowed)
        image = screen.image(source, actions, keys, masks)
        vector_columns.append(image)
        stats.append({'copy': copy, 'filtered_source_support': len(source),
                      'selected_image_support': len(image)})
        print('vector copy', copy, stats[-1], flush=True)
    ranks = {}
    for prime in (65521, 65537):
        old_rank, _, _ = sextic.rank_with_pivots(old_columns, prime)
        joint_rank, _, _ = sextic.rank_with_pivots(old_columns+vector_columns, prime)
        augmented_rank, _, _ = sextic.rank_with_pivots(old_columns+vector_columns+[defect], prime)
        ranks[str(prime)] = {'old': old_rank, 'old_plus_vector_k9': joint_rank,
                             'with_defect': augmented_rank}
    assert ranks['65521'] == ranks['65537']
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s4-k9-joint-screen-payload-v1',
                                 'columns': [[[a, alpha, mask, re, im]
                                              for (a, alpha, mask), (re, im) in sorted(column.items())]
                                             for column in vector_columns]},
                                separators=(',', ':')).encode())
    report = {'schema': 'coupled-vector-320-t4-s4-k9-joint-screen-v1',
              'passed': True, 'old_columns': len(old_columns),
              'vector_k9_columns': len(vector_columns),
              'selected_keys': len(keys), 'allowed_source_masks': len(allowed),
              'stats': stats, 'ranks': ranks,
              'payload': str(PAYLOAD.relative_to(ROOT)),
              'payload_sha256': sha(PAYLOAD),
              'bindings': {str(path.relative_to(ROOT)): sha(path)
                           for path in bindings+[phase_path]},
              'boundary': 'Ranks only on union of old selected rows and defect rows. Vector k7/k8, off-support vector spill, the full fourth-order coefficient and irreducibility remain open.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'ranks': ranks, 'selected_keys': len(keys)}, sort_keys=True), flush=True)


if __name__ == '__main__':
    main()
