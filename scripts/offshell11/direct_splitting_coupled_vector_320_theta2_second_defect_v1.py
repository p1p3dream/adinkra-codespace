#!/usr/bin/env python3
"""Exact theta5 momentum defect of the corrected coupled first-lift witness."""

import gzip
import hashlib
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_theta2_first_lift_independent_v1 as replay
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = replay.BASE
OUT = BASE / 'coupled_vector_320_theta2_second_defect_v1.json'
PAYLOAD = BASE / 'coupled_vector_320_theta2_second_defect_sparse_v1.json.gz'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    witness = json.loads(replay.WITNESS.read_text())
    checked = json.loads(replay.OUT.read_text())
    assert witness['passed'] and checked['passed']
    witness['common_denominator'] = checked['integer_scale']
    phase = json.loads((ROOT / 'docs/11d-offshell-work/P06/'
                        'actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())[
                        'abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    terms = replay.sources(witness, spinor)
    form_actions = sextic.projected_actions(gamma, c, metric, dual_gamma)
    vector_actions = {}
    for ext in (0, 1):
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        raw[ext] = c.astype(complex)
        projected, _ = jet.project(raw, dual_gamma, metric)
        vector_actions[ext] = [[(a, alpha, complex(projected[a][alpha, beta]))
                                for a in range(11) for alpha in range(32)
                                if projected[a][alpha, beta]]
                               for beta in range(32)]
    momentum = c@g[1]
    paction = [[(rho, complex(momentum[beta, rho]))
                for rho in range(32) if momentum[beta, rho]]
               for beta in range(32)]
    out = defaultdict(complex)
    records = 0
    for j, scale, source in terms:
        actions = form_actions if j < 30 else vector_actions
        for (ext, mask), value in source.items():
            for beta in range(32):
                for rho, pvalue in paction[beta]:
                    if mask >> rho & 1:
                        continue
                    orientation = -1 if (mask & ((1 << rho)-1)).bit_count() & 1 else 1
                    quintic = mask | (1 << rho)
                    for a, alpha, coefficient in actions[ext][beta]:
                        out[(a, alpha, quintic)] += scale*value*pvalue*orientation*coefficient
                        records += 1
    result = {key: old.gaussian(value) for key, value in out.items() if value}
    assert result
    payload = {'schema': 'direct-splitting-coupled-vector-320-theta2-second-defect-sparse-v1',
               'integer_scale': witness['common_denominator'],
               'rows': [[a, alpha, mask, pair[0], pair[1]]
                        for (a, alpha, mask), pair in sorted(result.items())]}
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps(payload, separators=(',', ':')).encode())
    report = {
        'schema': 'direct-splitting-coupled-vector-320-theta2-second-defect-v1',
        'passed': True,
        'integer_scale': witness['common_denominator'],
        'first_lift_terms': len(terms),
        'raw_momentum_records': records,
        'projected_theta5_support': len(result),
        'selected_mod32_support': sum(sextic.selected(*key) for key in result),
        'maximum_absolute_coefficient': max(max(abs(x) for x in pair)
                                             for pair in result.values()),
        'payload': str(PAYLOAD.relative_to(ROOT)),
        'payload_sha256': sha(PAYLOAD),
        'bindings': {str(p.relative_to(ROOT)): sha(p)
                     for p in (replay.WITNESS, replay.OUT, Path(__file__))},
        'boundary': ('Full theta5 second-order defect of the fixed eight-term '
                     'first-lift representative. It has not been reduced '
                     'against all four-form and vector theta6 corrections; '
                     'nonzero defect alone is not an obstruction.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'support': len(result),
                      'selected_support': report['selected_mod32_support'],
                      'payload_sha256': sha(PAYLOAD)}))


if __name__ == '__main__':
    main()
