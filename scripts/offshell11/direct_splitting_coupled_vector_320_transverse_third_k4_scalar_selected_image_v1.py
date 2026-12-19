#!/usr/bin/env python3
"""Selected images of all ten vector-parent k4 scalar/null-leg channels."""
import argparse
import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_third_old_theta8_k2k3_selected_batch_v1 as filtered
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta8_selected_image as screen
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
HIGHEST = BASE/'coupled_vector_320_theta8_highest_k4_scalar_v1.json'

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def norm(value):
    re, im = old.gaussian(value)
    return abs(re)+abs(im)

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('power', type=int, choices=(1, 2))
    args = parser.parse_args()
    power = args.power
    defect_path = BASE/f'coupled_vector_320_transverse_third_s{power}_defect_sparse_v1.json.gz'
    out = BASE/f'coupled_vector_320_transverse_third_s{power}_vector_k4_scalar_selected_image_v1.json'
    binary = BASE/f'coupled_vector_320_transverse_third_s{power}_vector_k4_scalar_selected_image_v1.json.gz'
    assert not out.exists() and not binary.exists()
    highest = json.loads(HIGHEST.read_text())
    assert highest['passed'] and highest['multiplicity'] == 5
    with gzip.open(defect_path, 'rt') as handle:
        defect = json.load(handle)['rows']
    keys = {(a, alpha, mask) for a, alpha, mask, _, _ in defect}
    assert len(keys) == (98858 if power == 1 else 98128)
    masks = {mask for _, _, mask in keys}
    allowed = {mask | (1 << beta) for mask in masks
               for beta in range(32) if not (mask >> beta & 1)
               and ((mask | (1 << beta)) & 65535).bit_count() == 4}
    phase_path = ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual = [c@x@(-c) for x in gamma]
    actions = {}
    for leg in (0, 1):
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        raw[leg] = c.astype(complex)
        projected, _ = jet.project(raw, dual, metric)
        actions[leg] = [[(a, alpha, complex(projected[a][alpha, beta]))
                         for a in range(11) for alpha in range(32)
                         if projected[a][alpha, beta]]
                        for beta in range(32)]
    maximum_action = max(norm(value) for leg in actions.values()
                         for beta in leg for _, _, value in beta)
    columns, stats = [], []
    for copy, seed in enumerate(highest['basis']):
        records = [[[radical, active, value, 1]
                    for radical, active, value in seed]]
        assembly_bound = len(seed)*max(abs(value) for _, _, value in seed)
        assert assembly_bound < 2**53
        for leg in (0, 1):
            source = filtered.filtered_source(records, [()], {(): {leg: 1}}, spinor, allowed)
            target_bound = sum(norm(value) for value in source.values())*maximum_action
            assert target_bound < 2**53
            image = screen.image(source, {leg: actions[leg]}, keys, masks)
            columns.append({'grade': 4, 'type': 'scalar', 'copy': copy,
                            'null_leg': leg,
                            'rows': [[a, alpha, mask, re, im]
                                     for (a, alpha, mask), (re, im) in sorted(image.items())]})
            stats.append({'copy': copy, 'null_leg': leg,
                          'source_support': len(source), 'selected_image_support': len(image),
                          'source_assembly_L1_bound': assembly_bound,
                          'target_intermediate_L1_bound': target_bound})
            print('copy', copy, 'leg', leg, 'source', len(source),
                  'image', len(image), flush=True)
    encoded = json.dumps({'schema': 'coupled-vector-320-transverse-third-k4-scalar-selected-image-payload-v1',
                          'columns': columns}, separators=(',', ':')).encode()
    with binary.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(encoded)
    report = {'schema': f'coupled-vector-320-transverse-third-s{power}-k4-scalar-selected-image-v1',
              'passed': True, 'columns': len(columns), 'selected_target_keys': len(keys),
              'stats': stats, 'payload': str(binary.relative_to(ROOT)),
              'payload_sha256': sha(binary),
              'bindings': {str(p.relative_to(ROOT)): sha(p)
                           for p in (HIGHEST, defect_path, phase_path, Path(__file__),
                                     Path(jet.__file__))},
              'boundary': 'All ten k4 scalar/null-leg selected images, exactly representable below 2^53. Full coupled solve and off-support spill remain separate.'}
    out.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(out.relative_to(ROOT)),
                      'sha256': sha(out), 'payload_bytes': binary.stat().st_size}), flush=True)

if __name__ == '__main__':
    main()
