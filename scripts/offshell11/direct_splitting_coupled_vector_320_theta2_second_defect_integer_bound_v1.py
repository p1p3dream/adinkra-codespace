#!/usr/bin/env python3
"""Conservative exact-integer bound for the coupled theta5 defect stream."""

import hashlib
import json
import sys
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
DEFECT = BASE / 'coupled_vector_320_theta2_second_defect_v1.json'
OUT = BASE / 'coupled_vector_320_theta2_second_defect_integer_bound_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def norm(value):
    re, im = old.gaussian(value)
    return abs(re)+abs(im)


def main():
    assert not OUT.exists()
    witness = json.loads(replay.WITNESS.read_text())
    defect = json.loads(DEFECT.read_text())
    assert witness['passed'] and defect['passed']
    witness['common_denominator'] = defect['integer_scale']
    phase = json.loads((ROOT / 'docs/11d-offshell-work/P06/'
                        'actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())[
                        'abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    terms = replay.sources(witness, spinor)
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    form_actions = sextic.projected_actions(gamma, c, metric, dual_gamma)
    max_action = max(norm(value) for rows in form_actions.values()
                     for row in rows for _, _, value in row)
    for ext in (0, 1):
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        raw[ext] = c.astype(complex)
        projected, _ = jet.project(raw, dual_gamma, metric)
        max_action = max(max_action,
                         max(norm(value) for matrix in projected
                             for row in matrix for value in row))
    max_momentum = max(norm(value) for row in c@g[1] for value in row)
    records = [{'column': j, 'integer_factor': abs(factor),
                'maximum_source_L1': max(norm(value) for value in source.values())}
               for j, factor, source in terms]
    max_term = max(x['integer_factor']*x['maximum_source_L1']
                   for x in records)*max_momentum*max_action
    bound = defect['raw_momentum_records']*max_term
    assert bound < 2**53
    report = {
        'schema': 'direct-splitting-coupled-vector-320-theta2-second-defect-integer-bound-v1',
        'passed': True,
        'per_column': records,
        'maximum_momentum_L1': max_momentum,
        'maximum_projected_action_L1': max_action,
        'maximum_forward_term_L1_bound': max_term,
        'raw_record_count': defect['raw_momentum_records'],
        'all_intermediate_accumulator_L1_bound': bound,
        'ieee754_exact_integer_limit': 2**53,
        'bindings': {str(p.relative_to(ROOT)): sha(p)
                     for p in (replay.WITNESS, DEFECT, Path(__file__))},
        'boundary': ('Conservative arithmetic bound for the fixed theta5 '
                     'defect stream only. Full second-order cancellation '
                     'is certified separately.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'bound': bound, 'limit': 2**53}))


if __name__ == '__main__':
    main()
