#!/usr/bin/env python3
"""Exact vector-parent scalar/null-leg images on the s2 grade-four holdout."""

import argparse
import gzip
import hashlib
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s4_selected_defect_v1 as prior
import direct_splitting_coupled_vector_320_t4_s1_k4_old_targeted4_image_v1 as old_image
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
RESIDUAL = BASE / 'coupled_vector_320_t4_s2_grade4_holdout_residual_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('k', type=int, choices=(4, 5))
    args = parser.parse_args()
    highest_path = BASE / f'coupled_vector_320_theta10_highest_k{args.k}_scalar_v1.json'
    highest = json.loads(highest_path.read_text())
    count = 2 if args.k == 4 else 5
    assert highest['passed'] and highest['multiplicity'] == count
    residual = json.loads(RESIDUAL.read_text())
    assert residual['passed'] and len(residual['residual_rows']) == 96
    keys = {tuple(row[:3]) for row in residual['residual_rows']}
    masks = {mask for _, _, mask in keys}
    beta_range = range(16, 32) if args.k == 4 else range(16)
    allowed = {mask | (1 << beta) for mask in masks
               for beta in beta_range if not (mask >> beta) & 1}
    phase_path = ROOT / 'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    actions = {}
    for leg in (0, 1):
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        raw[leg] = c.astype(complex)
        projected, _ = jet.project(raw, dual_gamma, metric)
        actions[leg] = [[(a, alpha, old.gaussian(complex(projected[a][alpha, beta])))
                         for a in range(11) for alpha in range(32)
                         if projected[a][alpha, beta]] for beta in range(32)]
    columns = []
    for copy, seed in enumerate(highest['basis']):
        records = [[[radical, active, coefficient, 1]
                    for radical, active, coefficient in seed]]
        for leg in (0, 1):
            source, bound, included = old_image.filtered_exact_source(
                records, [()], {(): {leg: 1}}, spinor, allowed)
            out = defaultdict(lambda: [0, 0])
            forward = 0
            for (external, mask), pair in source.items():
                assert external == leg
                remaining = mask & (0xffff0000 if args.k == 4 else 0xffff)
                while remaining:
                    bit = remaining & -remaining
                    beta = bit.bit_length() - 1
                    remaining ^= bit
                    target = mask ^ bit
                    if target not in masks:
                        continue
                    orientation = -1 if (mask & (bit - 1)).bit_count() & 1 else 1
                    for a, alpha, action in actions[leg][beta]:
                        key = (a, alpha, target)
                        if key not in keys:
                            continue
                        re, im = prior.mul(pair, action)
                        slot = out[key]
                        slot[0] += orientation * re
                        slot[1] += orientation * im
                        forward += 1
            image = [[*key, *out[key]] for key in sorted(out) if any(out[key])]
            columns.append({'copy': copy, 'null_leg': leg,
                            'filtered_source_keys': len(source),
                            'source_assembly_L1_bound': bound,
                            'included_abstract_records': included,
                            'targeted_forward_records': forward,
                            'rows': image})
            print('COPY', args.k, copy, leg, len(image), flush=True)
    stem = f'coupled_vector_320_t4_s2_grade4_holdout_scalar_k{args.k}_v1'
    receipt_path, payload_path = BASE / f'{stem}.json', BASE / f'{stem}.json.gz'
    assert not receipt_path.exists() and not payload_path.exists()
    with payload_path.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s2-grade4-holdout-scalar-payload-v1',
                                 'columns': columns}, separators=(',', ':')).encode())
    dependencies = (Path(__file__), highest_path, RESIDUAL, phase_path,
                    Path(old_image.__file__), Path(jet.__file__), Path(prior.__file__))
    report = {
        'schema': 'coupled-vector-320-t4-s2-grade4-holdout-scalar-v1',
        'passed': True, 'k': args.k, 'columns': len(columns),
        'target_keys': len(keys),
        'nonzero_columns': sum(bool(item['rows']) for item in columns),
        'nonzero_rows_by_copy_leg': [len(item['rows']) for item in columns],
        'payload': str(payload_path.relative_to(ROOT)),
        'payload_sha256': sha(payload_path),
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in dependencies},
        'boundary': 'Vector scalar/null-leg images only on 96 s2 grade-four holdout coordinates. No lower-grade guard, all-selected, or full-target conclusion.',
    }
    receipt_path.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(receipt_path.relative_to(ROOT)),
                      'sha256': sha(receipt_path),
                      'nonzero_columns': report['nonzero_columns']}), flush=True)


if __name__ == '__main__':
    main()
