#!/usr/bin/env python3
"""Exact vector-parent k4/k5 vector9 image on recorded grade-four residual rows."""

import argparse
import gzip
import hashlib
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s4_mixed_full_replay_v1 as exact_source
import direct_splitting_coupled_vector_320_t4_s4_selected_defect_v1 as prior
import direct_splitting_coupled_vector_320_t4_s1_k4_old_targeted4_image_v1 as old_image
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_type768_physical_source as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
DEFECT = BASE/'coupled_vector_320_t4_s1_grade4_joint_selected_reduce_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('k', type=int, choices=(4, 5))
    parser.add_argument('copy', type=int)
    args = parser.parse_args()
    count = 10 if args.k == 4 else 13
    assert 0 <= args.copy < count
    descent_path = BASE/f'coupled_vector_320_theta10_vector_descent_k{args.k}_v1.json'
    descent = json.loads(descent_path.read_text())
    assert descent['passed'] and descent['copies'] == count
    source_payload = ROOT/descent['payload']
    assert sha(source_payload) == descent['payload_sha256']
    defect = json.loads(DEFECT.read_text())
    assert defect['passed'] and defect['nonzero_selected_grade4_residual_keys'] == 44529
    defect_payload = ROOT/defect['payload']
    assert sha(defect_payload) == defect['payload_sha256']
    with gzip.open(defect_payload, 'rt') as handle:
        keys = {tuple(row[:3]) for row in json.load(handle)['rows']}
    masks = {mask for _, _, mask in keys}
    beta_range = range(16, 32) if args.k == 4 else range(16)
    allowed = {mask | (1 << beta) for mask in masks
               for beta in beta_range if not (mask >> beta) & 1}
    with gzip.open(source_payload, 'rt') as handle:
        rows = json.load(handle)['rows']
    scale = 1
    for row in rows:
        for item in row[args.copy]:
            scale = math.lcm(scale, item[3])
    records = exact_source.combine(rows, [(args.copy, scale)])
    assert all(item[3] == 1 for row in records for item in row)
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
        actions[axis] = [[(a, alpha, old.gaussian(complex(projected[a][alpha, beta])))
                          for a in range(11) for alpha in range(32)
                          if projected[a][alpha, beta]] for beta in range(32)]
    exts = [(i,) for i in range(9)]
    transformed = {ext: {2+axis: coefficient
                         for axis, coefficient in adapter.vector_numerators(ext[0])}
                   for ext in exts}
    source, assembly_bound, included = old_image.filtered_exact_source(
        records, exts, transformed, spinor, allowed)
    out = defaultdict(lambda: [0, 0])
    forward = 0
    for (external, mask), source_pair in source.items():
        remaining = mask & (0xffff0000 if args.k == 4 else 0xffff)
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
                re, im = prior.mul(source_pair, action)
                slot = out[key]
                slot[0] += orientation*re
                slot[1] += orientation*im
                forward += 1
    image = [[a, alpha, mask, re, im]
             for (a, alpha, mask), (re, im) in sorted(out.items()) if re or im]
    stem = f'coupled_vector_320_t4_s1_vector9_k{args.k}_copy{args.copy}_targeted4_v1'
    receipt = BASE/f'{stem}.json'
    payload = BASE/f'{stem}.json.gz'
    assert not receipt.exists() and not payload.exists()
    with payload.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s1-vector9-targeted4-payload-v1',
                                 'rows': image}, separators=(',', ':')).encode())
    report = {
        'schema': 'coupled-vector-320-t4-s1-vector9-targeted4-v1',
        'passed': True, 'source_radical_degree': args.k, 'copy': args.copy,
        'integer_source_scale': scale, 'allowed_source_masks': len(allowed),
        'included_abstract_records': included, 'filtered_source_keys': len(source),
        'filtered_source_assembly_L1_bound': assembly_bound,
        'targeted_forward_records': forward,
        'nonzero_targeted_grade4_image_keys': len(image),
        'payload': str(payload.relative_to(ROOT)), 'payload_sha256': sha(payload),
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in
                     (descent_path, source_payload, DEFECT, defect_payload,
                      phase_path, Path(__file__), Path(old_image.__file__), Path(jet.__file__))},
        'boundary': 'Exact vector-parent image restricted to recorded nonzero grade-four residual rows. k4 channels also require a grade-three guard. Off-support rows and full fourth-order repair remain open.',
    }
    receipt.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(receipt.relative_to(ROOT)), 'sha256': sha(receipt),
                      'nonzero': len(image), 'filtered_source': len(source),
                      'forward': forward}), flush=True)


if __name__ == '__main__':
    main()
