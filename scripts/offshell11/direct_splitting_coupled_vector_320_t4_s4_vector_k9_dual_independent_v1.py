#!/usr/bin/env python3
"""Replay the k9 vector responses from full sources and direct row contraction."""

import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_type768_physical_source as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
DESCENT = BASE / 'coupled_vector_320_theta10_vector_descent_k9_v1.json'
DUAL = BASE / 'coupled_vector_320_t4_s4_old_joint_nogo_v1.json'
FIRST = BASE / 'coupled_vector_320_t4_s4_vector_k9_dual_v1.json'
OUT = BASE / 'coupled_vector_320_t4_s4_vector_k9_dual_independent_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    descent = json.loads(DESCENT.read_text())
    dual = json.loads(DUAL.read_text())
    first = json.loads(FIRST.read_text())
    assert all(x['passed'] for x in (descent, dual, first))
    payload_path = ROOT / descent['payload']
    assert sha(payload_path) == descent['payload_sha256']
    with gzip.open(payload_path, 'rt') as handle:
        abstract = json.load(handle)['rows']
    phase_path = ROOT / 'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    projected = {}
    for axis in range(2, 11):
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        raw[axis] = c.astype(complex)
        projected[axis], _ = jet.project(raw, dual_gamma, metric)
    exts = [(i,) for i in range(9)]
    transformed = {ext: {2+axis: coefficient
                         for axis, coefficient in adapter.vector_numerators(ext[0])}
                   for ext in exts}
    results = []
    for copy in range(2):
        source = old.source_column([row[copy] for row in abstract], exts,
                                   transformed, spinor)
        values = []
        for a, alpha, mask, component, weight in dual['exact_dual_rows']:
            value = 0j
            for beta in range(32):
                bit = 1 << beta
                if mask & bit:
                    continue
                sign = -1 if (mask & (bit-1)).bit_count() & 1 else 1
                source_mask = mask | bit
                for axis in range(2, 11):
                    coefficient = projected[axis][a][alpha, beta]
                    if coefficient:
                        value += source.get((axis, source_mask), 0)*sign*coefficient
            pair = old.gaussian(value)
            values.append(pair[component])
        response = sum(row[4]*value for row, value in zip(dual['exact_dual_rows'], values))
        assert response == first['results'][copy]['exact_dual_response']
        results.append({'copy': copy, 'full_source_support': len(source),
                        'active_dual_rows': sum(bool(value) for value in values),
                        'exact_dual_response': response})
    report = {'schema': 'coupled-vector-320-t4-s4-vector-k9-dual-independent-v1',
              'passed': True, 'results': results,
              'bindings': {str(path.relative_to(ROOT)): sha(path)
                           for path in (DESCENT, payload_path, DUAL, FIRST,
                                        phase_path, Path(__file__))},
              'boundary': 'Independent full-source and direct-row replay of two k9 vector responses only. This removes one old-only dual obstruction, not the complete fourth-order lift.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'results': results}, sort_keys=True), flush=True)


if __name__ == '__main__':
    main()
