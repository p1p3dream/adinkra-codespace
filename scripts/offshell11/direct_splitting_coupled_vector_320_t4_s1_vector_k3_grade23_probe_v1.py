#!/usr/bin/env python3
"""Exact vector-parent k3 images on recorded grade-two and grade-three rows."""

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
import direct_splitting_coupled_vector_320_t4_s1_grade2_old_k3_probe_v1 as grade2_probe
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_type768_physical_source as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
SOURCE = BASE/'coupled_vector_320_theta8_vector_descent_k3_v1.json'
GRADE2 = BASE/'coupled_vector_320_t4_s1_grade2_full_v1.json'
GRADE3 = BASE/'coupled_vector_320_t4_s1_grade3_probe_residual_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('copy', type=int)
    args = parser.parse_args()
    assert 0 <= args.copy < 6
    stem = f'coupled_vector_320_t4_s1_vector_k3_vector9_copy{args.copy}_grade23_probe_v1'
    receipt_path, payload_path = BASE/f'{stem}.json', BASE/f'{stem}.json.gz'
    assert not receipt_path.exists() and not payload_path.exists()
    source_receipt = json.loads(SOURCE.read_text())
    assert source_receipt['passed'] and source_receipt['copies'] == 6
    source_payload = ROOT/source_receipt['payload']
    assert sha(source_payload) == source_receipt['payload_sha256']
    with gzip.open(source_payload, 'rt') as handle:
        rows = json.load(handle)['rows']
    scale = math.lcm(*(item[3] for row in rows for item in row[args.copy]))
    records = exact_source.combine(rows, [(args.copy, scale)])
    assert all(item[3] == 1 for row in records for item in row)
    exts = [(i,) for i in range(9)]
    transformed = {ext: {2+axis: coefficient
                         for axis, coefficient in adapter.vector_numerators(ext[0])}
                   for ext in exts}
    defect2 = json.loads(GRADE2.read_text())
    defect3 = json.loads(GRADE3.read_text())
    assert defect2['passed'] and defect2['nonzero_full_grade2_residual_keys'] == 2355840
    assert defect3['passed'] and defect3['nonzero_selected_grade3_residual_keys'] == 26792
    payload2, payload3 = ROOT/defect2['payload'], ROOT/defect3['payload']
    assert sha(payload2) == defect2['payload_sha256']
    assert sha(payload3) == defect3['payload_sha256']
    with gzip.open(payload2, 'rt') as handle:
        keys2 = {tuple(row[:3]) for row in json.load(handle)['rows']
                 if grade2_probe.probe_selected(*row[:3])}
    with gzip.open(payload3, 'rt') as handle:
        keys3 = {tuple(row[:3]) for row in json.load(handle)['rows']}
    assert len(keys2) == 9105 and len(keys3) == 26792 and not keys2.intersection(keys3)
    keys = keys2 | keys3
    masks = {mask for _, _, mask in keys}
    allowed = {mask | (1 << beta) for mask in masks
               for beta in range(32) if not (mask >> beta) & 1
               and ((mask | (1 << beta)) & 0xffff).bit_count() == 3}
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
    source, assembly_bound, included = old_image.filtered_exact_source(
        records, exts, transformed, spinor, allowed)
    out = defaultdict(lambda: [0, 0])
    forward = 0
    for (external, mask), source_pair in source.items():
        remaining = mask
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
                cell = out[key]
                cell[0] += orientation*re
                cell[1] += orientation*im
                forward += 1
    image = [[a, alpha, mask, re, im]
             for (a, alpha, mask), (re, im) in sorted(out.items()) if re or im]
    by_grade = {grade: sum((mask & 0xffff).bit_count() == grade
                           for _, _, mask, _, _ in image) for grade in (2, 3)}
    with payload_path.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s1-vector-k3-grade23-probe-payload-v1',
                                 'rows': image}, separators=(',', ':')).encode())
    bindings = [Path(__file__), SOURCE, source_payload, GRADE2, payload2, GRADE3,
                payload3, phase_path, Path(old_image.__file__), Path(jet.__file__),
                Path(grade2_probe.__file__)]
    report = {
        'schema': 'coupled-vector-320-t4-s1-vector-k3-grade23-probe-v1',
        'passed': True, 'copy': args.copy, 'integer_source_scale': scale,
        'grade2_target_keys': len(keys2), 'grade3_target_keys': len(keys3),
        'allowed_source_masks': len(allowed), 'included_abstract_records': included,
        'filtered_source_keys': len(source),
        'filtered_source_assembly_L1_bound': assembly_bound,
        'targeted_forward_records': forward, 'nonzero_by_grade': by_grade,
        'payload': str(payload_path.relative_to(ROOT)), 'payload_sha256': sha(payload_path),
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'Exact image of one vector-parent k3 channel only on originally nonzero sampled grade-two and grade-three rows. Full lower-grade guard, initially zero rows, full target and irreducibility remain open.',
    }
    receipt_path.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(receipt_path.relative_to(ROOT)),
                      'sha256': sha(receipt_path), 'nonzero_by_grade': by_grade,
                      'filtered_source': len(source), 'forward': forward}), flush=True)


if __name__ == '__main__':
    main()
