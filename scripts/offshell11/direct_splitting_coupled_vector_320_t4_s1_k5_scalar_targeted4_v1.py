#!/usr/bin/env python3
"""Exact vector-parent k5 scalar/null-leg images on recorded grade-four residual rows."""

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

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
HIGHEST = BASE/'coupled_vector_320_theta10_highest_k5_scalar_v1.json'
DEFECT = BASE/'coupled_vector_320_t4_s1_grade4_joint_selected_reduce_v1.json'
OUT = BASE/'coupled_vector_320_t4_s1_k5_scalar_targeted4_v1.json'
PAYLOAD = OUT.with_suffix('.json.gz')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    highest = json.loads(HIGHEST.read_text())
    defect = json.loads(DEFECT.read_text())
    assert highest['passed'] and highest['multiplicity'] == 5
    assert defect['passed'] and defect['nonzero_selected_grade4_residual_keys'] == 44529
    defect_payload = ROOT/defect['payload']
    assert sha(defect_payload) == defect['payload_sha256']
    with gzip.open(defect_payload, 'rt') as handle:
        keys = {tuple(row[:3]) for row in json.load(handle)['rows']}
    masks = {mask for _, _, mask in keys}
    allowed = {mask | (1 << beta) for mask in masks
               for beta in range(16) if not (mask >> beta) & 1}
    phase_path = ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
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
    stats = []
    for copy, seed in enumerate(highest['basis']):
        records = [[[radical, active, coefficient, 1]
                    for radical, active, coefficient in seed]]
        for leg in (0, 1):
            source, assembly_bound, included = old_image.filtered_exact_source(
                records, [()], {(): {leg: 1}}, spinor, allowed)
            out = defaultdict(lambda: [0, 0])
            forward = 0
            for (external, mask), source_pair in source.items():
                assert external == leg
                remaining = mask & 0xffff
                while remaining:
                    bit = remaining & -remaining
                    beta = bit.bit_length()-1
                    remaining ^= bit
                    target = mask ^ bit
                    if target not in masks:
                        continue
                    orientation = -1 if (mask & (bit-1)).bit_count() & 1 else 1
                    for a, alpha, action in actions[leg][beta]:
                        key = (a, alpha, target)
                        if key not in keys:
                            continue
                        re, im = prior.mul(source_pair, action)
                        slot = out[key]
                        slot[0] += orientation*re
                        slot[1] += orientation*im
                        forward += 1
            rows = [[a, alpha, mask, re, im]
                    for (a, alpha, mask), (re, im) in sorted(out.items()) if re or im]
            columns.append({'copy': copy, 'null_leg': leg, 'rows': rows})
            stats.append({'copy': copy, 'null_leg': leg,
                          'included_abstract_records': included,
                          'filtered_source_keys': len(source),
                          'source_assembly_L1_bound': assembly_bound,
                          'targeted_forward_records': forward,
                          'nonzero_targeted_grade4_image_keys': len(rows)})
            print(copy, leg, len(source), len(rows), flush=True)
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s1-k5-scalar-targeted4-payload-v1',
                                 'columns': columns}, separators=(',', ':')).encode())
    report = {
        'schema': 'coupled-vector-320-t4-s1-k5-scalar-targeted4-v1',
        'passed': True, 'columns': len(columns), 'stats': stats,
        'residual_rows': len(keys), 'allowed_source_masks': len(allowed),
        'payload': str(PAYLOAD.relative_to(ROOT)), 'payload_sha256': sha(PAYLOAD),
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in
                     (HIGHEST, DEFECT, defect_payload, phase_path,
                      Path(__file__), Path(old_image.__file__), Path(jet.__file__))},
        'boundary': 'Exact vector-parent k5 scalar/null-leg images on recorded nonzero grade-four rows only. These cannot alter grade three. Off-support rows and full fourth-order solution remain open.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'stats': stats}), flush=True)


if __name__ == '__main__':
    main()
