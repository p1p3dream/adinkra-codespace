#!/usr/bin/env python3
"""Prove every complex-float integer operation in the full forward replay is exact."""

import gzip
import hashlib
import itertools
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_image as prior
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_theta6_lowering as lowering
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
SELECTED = BASE / 'coupled_vector_320_theta2_second_selected_exact_v1.json'
FORWARD = BASE / 'coupled_vector_320_theta2_second_full_forward_v1.json'
OUT = BASE / 'coupled_vector_320_theta2_second_forward_integer_bound_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def norm(value):
    re, im = prior.gaussian(value)
    return abs(re)+abs(im)


def main():
    assert not OUT.exists()
    selected = json.loads(SELECTED.read_text())
    forward = json.loads(FORWARD.read_text())
    assert selected['passed'] and forward['passed']
    with gzip.open(lowering.PAYLOAD, 'rt') as handle:
        payload = json.load(handle)['modules']
    receipt = json.loads(lowering.OUT.read_text())
    labels = json.loads(sextic.OUT.read_text())['source_channel_labels']
    phase = json.loads((ROOT / 'docs/11d-offshell-work/P06/'
                        'actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())[
                        'abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = prior.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    actions = sextic.projected_actions(gamma, c, metric, dual_gamma)
    max_action = max(norm(value) for rows in actions.values()
                     for row in rows for _, _, value in row)
    momentum = c@g[1]
    max_momentum = max(norm(value) for row in momentum for value in row)
    records = []
    for j, numerator, denominator in selected['nonzero_old_fourform_theta6_terms']:
        branch, degree, copy = labels[j]
        label = branch[:2] if branch.startswith('84') else branch
        index = receipt['modules'][label]['copy_labels'].index([degree, copy])
        length = lowering.transport.LENGTHS[label]
        exts = list(itertools.combinations(range(9), length))
        transformed = {ext: prior.vector_transport(ext, branch) for ext in exts}
        source = prior.source_column([row[index] for row in payload[label]],
                                     exts, transformed, spinor)
        max_source = max(norm(value) for value in source.values())
        factor = abs(numerator*(55//denominator))
        records.append({'column': j, 'source_support': len(source),
                        'maximum_source_L1': max_source,
                        'integer_factor': factor,
                        'factor_times_source': factor*max_source})
    assert sum(x['source_support'] for x in records) == forward['source_records']
    max_term = max(x['factor_times_source'] for x in records)*max_momentum*max_action
    # The triangular inequality bounds every intermediate accumulator by
    # the number of forward records times the largest individual term.
    accumulation_bound = forward['forward_records']*max_term
    assert accumulation_bound < 2**53
    report = {
        'schema': 'direct-splitting-coupled-vector-320-theta2-second-forward-integer-bound-v1',
        'passed': True,
        'per_column': records,
        'maximum_momentum_L1': max_momentum,
        'maximum_projected_action_L1': max_action,
        'maximum_forward_term_L1_bound': max_term,
        'forward_record_count': forward['forward_records'],
        'all_intermediate_accumulator_L1_bound': accumulation_bound,
        'ieee754_exact_integer_limit': 2**53,
        'bindings': {str(p.relative_to(ROOT)): sha(p)
                     for p in (SELECTED, FORWARD, lowering.PAYLOAD,
                               Path(__file__))},
        'boundary': ('A conservative exact-arithmetic bound for the previous '
                     'integer-valued complex forward replay. It does not '
                     'certify the defect producer separately or later lifts.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'accumulation_bound': accumulation_bound,
                      'limit': 2**53}))


if __name__ == '__main__':
    main()
