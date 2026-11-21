#!/usr/bin/env python3
"""Conservative exact-integer bound for the selected s^3 third defect."""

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
import direct_splitting_coupled_vector_320_theta2_third_source_integer_bound_v1 as bound
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
SELECTED = BASE / 'coupled_vector_320_transverse_pure_second_exact_v1.json'
DEFECT = BASE / 'coupled_vector_320_transverse_third_s3_defect_v1.json'
OUT = BASE / 'coupled_vector_320_transverse_third_s3_integer_bound_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    selected = json.loads(SELECTED.read_text())
    defect = json.loads(DEFECT.read_text())
    assert selected['passed'] and defect['passed']
    with gzip.open(lowering.PAYLOAD, 'rt') as handle:
        payload = json.load(handle)['modules']
    receipt = json.loads(lowering.OUT.read_text())
    labels = json.loads(sextic.OUT.read_text())['source_channel_labels']
    phase = json.loads((ROOT / 'docs/11d-offshell-work/P06/'
                        'actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())[
                        'abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = prior.spinor_maps(g, c, phase, cd.charge_dual())
    max_spin = max(bound.norm(complex(*coefficient))
                   for block in spinor for _, coefficient in block)
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    actions = sextic.projected_actions(gamma, c, metric, dual_gamma)
    max_action = max(bound.norm(z) for ext in actions.values() for beta in ext
                     for _, _, z in beta)
    momentum = c@g[6]
    assert max(sum(bool(momentum[b, r]) for b in range(32)) for r in range(32)) <= 1
    assert max(sum(bool(momentum[b, r]) for r in range(32)) for b in range(32)) <= 1
    max_momentum = max(bound.norm(complex(z)) for z in momentum.flat)
    rows = []
    source_sum = 0
    for j, numerator, denominator in selected['nonzero_old_fourform_theta6_terms']:
        branch, degree, copy = labels[j]
        label = branch[:2] if branch.startswith('84') else branch
        index = receipt['modules'][label]['copy_labels'].index([degree, copy])
        records = [row[index] for row in payload[label]]
        assembly = bound.source_bound(records, branch, 6, max_spin)
        exts = list(itertools.combinations(range(9), lowering.transport.LENGTHS[label]))
        transformed = {ext: prior.vector_transport(ext, branch) for ext in exts}
        source = prior.source_column(records, exts, transformed, spinor)
        assert 165 % denominator == 0
        factor = numerator * (165 // denominator)
        l1 = sum(bound.norm(z) for z in source.values())
        source_sum += abs(factor)*l1
        rows.append({'channel': [branch, degree, copy], 'source_support': len(source),
                     'source_L1': l1, 'integer_factor': factor,
                     'weighted_source_L1': abs(factor)*l1,
                     'assembly_L1_bound': assembly['source_L1_accumulation_bound']})
        print('bounded', j, len(source), flush=True)
        del source
    target_bound = source_sum * max_momentum * max_action
    assert target_bound < 2**53
    report = {
        'schema': 'direct-splitting-coupled-vector-320-transverse-third-s3-integer-bound-v1',
        'passed': True,
        'source_terms': rows,
        'weighted_source_global_L1': source_sum,
        'maximum_momentum_L1': max_momentum,
        'maximum_projected_action_L1': max_action,
        'per_target_intermediate_L1_bound': target_bound,
        'ieee754_exact_integer_limit': 2**53,
        'proof': ('Every assembled source coefficient has an independently '
                  'conservative dyadic assembly bound below 2^53. For a fixed '
                  'theta7 target coordinate and a fixed theta6 source key, '
                  'the target mask determines the added spinor bit uniquely; '
                  'the opposite-null momentum has at most one nonzero entry '
                  'per row and column. Thus that source key contributes at '
                  'most once, and every intermediate target accumulator is '
                  'bounded by the global weighted source L1 times the largest '
                  'momentum and projected-action L1 norms.'),
        'bindings': {str(p.relative_to(ROOT)): sha(p) for p in
                     (SELECTED, DEFECT, lowering.PAYLOAD, sextic.OUT,
                      Path(bound.__file__), Path(__file__))},
        'boundary': ('Certifies exact integer arithmetic of the selected '
                     's-cubed theta7 defect producer. It does not solve the '
                     'theta8 correction image or the full third-order gate.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'target_bound': target_bound, 'limit': 2**53}))


if __name__ == '__main__':
    main()
