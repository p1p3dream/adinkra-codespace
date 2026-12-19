#!/usr/bin/env python3
"""Independently replay both vector-parent scalar k2 grade-one/two images."""

import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_third_old_theta8_k2k3_selected_batch_v1 as filtered
import direct_splitting_coupled_vector_320_t4_s1_grade2_old_k3_probe_v1 as grade2_probe
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta8_selected_image as screen
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
SOURCE = BASE/'coupled_vector_320_theta10_highest_k2_lowtype_v1.json'
G1 = BASE/'coupled_vector_320_t4_s1_selected_defect_v1.json'
G2 = BASE/'coupled_vector_320_t4_s1_grade2_full_v1.json'
OUT = BASE/'coupled_vector_320_t4_s1_vector_k2_scalar_independent_audit_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_rows(receipt_path, bindings):
    receipt = json.loads(receipt_path.read_text())
    assert receipt['passed']
    payload = ROOT/receipt['payload']
    assert sha(payload) == receipt['payload_sha256']
    bindings.extend((receipt_path, payload))
    with gzip.open(payload, 'rt') as handle:
        return json.load(handle)['rows']


def main():
    assert not OUT.exists()
    bindings = [Path(__file__), SOURCE, Path(filtered.__file__), Path(screen.__file__),
                Path(jet.__file__), Path(grade2_probe.__file__)]
    source_receipt = json.loads(SOURCE.read_text())
    seed = source_receipt['modules']['scalar']['basis'][0]
    records = [[[radical, active, coefficient, 1]
                for radical, active, coefficient in seed]]
    keys1 = {tuple(row[:3]) for row in read_rows(G1, bindings)
             if (row[2] & 0xffff).bit_count() == 1}
    keys2 = {tuple(row[:3]) for row in read_rows(G2, bindings)
             if grade2_probe.probe_selected(*row[:3])}
    assert len(keys1) == 1240 and len(keys2) == 9105
    keys = keys1 | keys2
    masks = {mask for _, _, mask in keys}
    allowed = {mask | (1 << beta) for mask in masks
               for beta in range(32) if not (mask >> beta) & 1
               and ((mask | (1 << beta)) & 0xffff).bit_count() == 2}
    phase_path = ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    bindings.append(phase_path)
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual = [c @ x @ (-c) for x in gamma]
    supports = {}
    for leg in (0, 1):
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        raw[leg] = c.astype(complex)
        projected, _ = jet.project(raw, dual, metric)
        actions = [[(a, alpha, complex(projected[a][alpha, beta]))
                    for a in range(11) for alpha in range(32)
                    if projected[a][alpha, beta]] for beta in range(32)]
        source = filtered.filtered_source(records, [()], {(): {leg: 1}}, spinor, allowed)
        image = screen.image(source, {leg: actions}, keys, masks)
        path = BASE/f'coupled_vector_320_t4_s1_vector_k2_scalar_copy0_leg{leg}_grade12_probe_v1.json'
        expected = {tuple(row[:3]): tuple(row[3:]) for row in read_rows(path, bindings)}
        assert image == expected
        supports[str(leg)] = {'source': len(source), 'image': len(image)}
    report = {
        'schema': 'coupled-vector-320-t4-s1-vector-k2-scalar-independent-audit-v1',
        'passed': True, 'leg_supports': supports,
        'exact_float_paths_agree': True,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'Independent selected-row replay of both scalar k2 images. This does not establish a full-target correction or source constraint.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'leg_supports': supports}))


if __name__ == '__main__':
    main()
