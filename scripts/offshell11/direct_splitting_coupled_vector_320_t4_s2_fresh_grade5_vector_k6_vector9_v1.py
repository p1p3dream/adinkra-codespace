#!/usr/bin/env python3
"""Hodge-swapped vector-parent theta-ten k6 vector9 images on fresh grade five."""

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
import direct_splitting_coupled_vector_320_t4_s2_joint79_fresh_grade5_v1 as fresh
import direct_splitting_coupled_vector_320_t4_s1_k4_old_targeted4_image_v1 as old_image
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_type768_physical_source as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
DEFECT = BASE / 'coupled_vector_320_t4_s2_selected_defect_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    count = 10
    descent_path = BASE / 'coupled_vector_320_theta10_vector_descent_k4_v1.json'
    descent = json.loads(descent_path.read_text())
    assert descent['passed'] and descent['copies'] == count
    source_payload = ROOT / descent['payload']
    assert sha(source_payload) == descent['payload_sha256']
    defect = json.loads(DEFECT.read_text())
    assert defect['passed'] and defect['selected_nonzero_target_keys'] == 1001231
    bindings = {Path(__file__), Path(fresh.__file__), DEFECT}
    keys, _, counts = fresh.holdout_keys(defect, bindings)
    assert len(keys) == counts['5'] == 96
    masks = {mask for _, _, mask in keys}
    beta_range = range(16)
    allowed = {mask | (1 << beta) for mask in masks
               for beta in beta_range if not (mask >> beta) & 1}
    with gzip.open(source_payload, 'rt') as handle:
        rows = json.load(handle)['rows']
    rows = [[[[active, radical, numerator, denominator]
              for radical, active, numerator, denominator in terms]
             for terms in ext_row]
            for ext_row in rows]
    assert all(len(item[0]) == 6 and len(item[1]) == 4
               for ext_row in rows for terms in ext_row for item in terms)
    phase_path = ROOT / 'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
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
    transformed = {ext: {2 + axis: coefficient
                         for axis, coefficient in adapter.vector_numerators(ext[0])}
                   for ext in exts}
    columns = []
    for copy in range(count):
        scale = 1
        for row in rows:
            for item in row[copy]:
                scale = math.lcm(scale, item[3])
        records = exact_source.combine(rows, [(copy, scale)])
        assert all(item[3] == 1 for row in records for item in row)
        source, bound, included = old_image.filtered_exact_source(
            records, exts, transformed, spinor, allowed)
        out = defaultdict(lambda: [0, 0])
        forward = 0
        for (external, mask), pair in source.items():
            remaining = mask & 0xffff
            while remaining:
                bit = remaining & -remaining
                beta = bit.bit_length() - 1
                remaining ^= bit
                target = mask ^ bit
                if target not in masks:
                    continue
                orientation = -1 if (mask & (bit - 1)).bit_count() & 1 else 1
                for a, alpha, action in actions[external][beta]:
                    key = (a, alpha, target)
                    if key not in keys:
                        continue
                    re, im = prior.mul(pair, action)
                    slot = out[key]
                    slot[0] += orientation * re
                    slot[1] += orientation * im
                    forward += 1
        image = [[*key, *out[key]] for key in sorted(out) if any(out[key])]
        columns.append({'copy': copy, 'integer_source_scale': scale,
                        'filtered_source_keys': len(source),
                        'source_assembly_L1_bound': bound,
                        'included_abstract_records': included,
                        'targeted_forward_records': forward, 'rows': image})
        print('COPY', 6, copy, len(image), flush=True)
    stem = 'coupled_vector_320_t4_s2_fresh_grade5_vector_k6_vector9_v1'
    receipt_path, payload_path = BASE / f'{stem}.json', BASE / f'{stem}.json.gz'
    assert not receipt_path.exists() and not payload_path.exists()
    with payload_path.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s2-fresh-grade5-vector-k6-vector9-payload-v1',
                                 'columns': columns}, separators=(',', ':')).encode())
    dependencies = (descent_path, source_payload,
                    phase_path, Path(old_image.__file__), Path(jet.__file__),
                    Path(exact_source.__file__), Path(prior.__file__))
    report = {
        'schema': 'coupled-vector-320-t4-s2-fresh-grade5-vector-k6-vector9-v1',
        'passed': True, 'k': 6, 'copies': count, 'target_keys': len(keys),
        'nonzero_columns': sum(bool(item['rows']) for item in columns),
        'nonzero_rows_by_copy': [len(item['rows']) for item in columns],
        'payload': str(payload_path.relative_to(ROOT)),
        'payload_sha256': sha(payload_path),
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in set(dependencies) | bindings},
        'boundary': 'Hodge-swapped vector k4 vector9 descent images on 96 s2 grade-five coordinates. Candidate k6 sources only; independent highest-weight validation, lower-grade guards, all-selected and full target remain open.',
    }
    receipt_path.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(receipt_path.relative_to(ROOT)),
                      'sha256': sha(receipt_path),
                      'nonzero_columns': report['nonzero_columns']}), flush=True)


if __name__ == '__main__':
    main()
