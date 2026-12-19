#!/usr/bin/env python3
"""Full projected grade-one guard for the new k2 correction direction."""

import gzip
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s4_mixed_full_replay_v1 as exact_source
import direct_splitting_coupled_vector_320_t4_s4_selected_defect_v1 as prior
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
SOLUTION = BASE/'coupled_vector_320_t4_s1_grade1234_exact_selected_candidate_v1.json'
TRANSPORT = BASE/'coupled_vector_320_t4_s0_old_transport_k2_84_0_13_v1.json'
SCALAR = BASE/'coupled_vector_320_theta10_highest_k2_lowtype_v1.json'
OUT = BASE/'coupled_vector_320_t4_s1_grade1_new_candidate_full_guard_v1.json'
PAYLOAD = OUT.with_suffix('.json.gz')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def add_image(out, source, actions):
    forward = 0
    for (external, mask), pair in source.items():
        remaining = mask
        while remaining:
            bit = remaining & -remaining
            beta = bit.bit_length()-1
            remaining ^= bit
            target = mask ^ bit
            if (target & 0xffff).bit_count() != 1:
                continue
            orientation = -1 if (mask & (bit-1)).bit_count() & 1 else 1
            for a, alpha, action in actions[external][beta]:
                re, im = prior.mul(pair, action)
                cell = out[a, alpha, target]
                cell[0] += orientation*re
                cell[1] += orientation*im
                forward += 1
    return forward


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    solution = json.loads(SOLUTION.read_text())
    assert solution['passed'] and solution['selected_rows_zero']
    by_label = {term['label']: Fraction(*term['coefficient'])
                for term in solution['nonzero_terms']}
    common = solution['common_integer_multiplier']
    old_terms = [(copy, common*by_label[f'old_k2_84p_copy{copy}'])
                 for copy in range(13)]
    assert all(value.denominator == 1 for _, value in old_terms)
    old_terms = [(copy, int(value)) for copy, value in old_terms]
    vector_terms = [(leg, common*by_label[f'vector_k2_scalar_leg{leg}'])
                    for leg in (0, 1)]
    assert all(value.denominator == 1 for _, value in vector_terms)
    vector_terms = [(leg, int(value)) for leg, value in vector_terms]
    transport = json.loads(TRANSPORT.read_text())
    assert transport['passed']
    transport_payload = ROOT/transport['payload']
    assert sha(transport_payload) == transport['payload_sha256']
    with gzip.open(transport_payload, 'rt') as handle:
        transport_rows = json.load(handle)['rows']
    highest = json.loads(SCALAR.read_text())
    assert highest['passed'] and highest['modules']['scalar']['multiplicity'] == 1
    seed = highest['modules']['scalar']['basis'][0]
    phase_path = ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual = [c @ x @ (-c) for x in gamma]
    old_actions = sextic.projected_actions(gamma, c, metric, dual)
    old_actions = {ext: [[(a, alpha, old.gaussian(value))
                         for a, alpha, value in row] for row in rows]
                   for ext, rows in old_actions.items()}
    exts = list(itertools.combinations(range(9), lowering.LENGTHS['84']))
    transformed = {ext: old.vector_transport(ext, '84p') for ext in exts}
    records = exact_source.combine(transport_rows, old_terms)
    assert all(item[3] == 1 for row in records for item in row)
    source, old_bound = exact_source.exact_source_column(records, exts, transformed, spinor)
    out = defaultdict(lambda: [0, 0])
    old_source_keys = len(source)
    old_forward = add_image(out, source, old_actions)
    print('OLD', old_source_keys, old_forward, flush=True)
    del source
    vector_source_keys = {}
    vector_forward = {}
    vector_bounds = {}
    for leg, weight in vector_terms:
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        raw[leg] = c.astype(complex)
        projected, _ = jet.project(raw, dual, metric)
        actions = {leg: [[(a, alpha, old.gaussian(complex(projected[a][alpha, beta])))
                          for a in range(11) for alpha in range(32)
                          if projected[a][alpha, beta]] for beta in range(32)]}
        vector_records = [[[radical, active, coefficient*weight, 1]
                           for radical, active, coefficient in seed]]
        source, bound = exact_source.exact_source_column(
            vector_records, [()], {(): {leg: 1}}, spinor)
        vector_source_keys[str(leg)] = len(source)
        vector_bounds[str(leg)] = bound
        vector_forward[str(leg)] = add_image(out, source, actions)
        print('VECTOR', leg, len(source), vector_forward[str(leg)], flush=True)
        del source
    residual = [[a, alpha, mask, re, im]
                for (a, alpha, mask), (re, im) in sorted(out.items()) if re or im]
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s1-grade1-new-candidate-full-guard-payload-v1',
                                 'rows': residual}, separators=(',', ':')).encode())
    bindings = [Path(__file__), SOLUTION, TRANSPORT, transport_payload, SCALAR,
                phase_path, Path(exact_source.__file__), Path(jet.__file__)]
    report = {
        'schema': 'coupled-vector-320-t4-s1-grade1-new-candidate-full-guard-v1',
        'passed': not residual, 'full_grade1_zero': not residual,
        'integer_source_multiplier': common,
        'old_source_keys': old_source_keys, 'old_forward_records': old_forward,
        'old_source_assembly_L1_bound': old_bound,
        'vector_source_keys': vector_source_keys,
        'vector_forward_records': vector_forward,
        'vector_source_assembly_L1_bounds': vector_bounds,
        'visited_full_target_keys': len(out),
        'nonzero_full_grade1_rows': len(residual),
        'payload': str(PAYLOAD.relative_to(ROOT)), 'payload_sha256': sha(PAYLOAD),
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'Full projected grade-one guard for the k2 perturbation of the recorded candidate. Other grades, source constraints and irreducibility remain open.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'full_zero': not residual, 'nonzero': len(residual),
                      'visited': len(out)}), flush=True)


if __name__ == '__main__':
    main()
