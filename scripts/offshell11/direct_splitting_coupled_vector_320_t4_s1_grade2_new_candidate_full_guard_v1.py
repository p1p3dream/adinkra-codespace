#!/usr/bin/env python3
"""Full projected grade-two guard for the exact selected four-grade candidate."""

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
import direct_splitting_coupled_vector_320_t4_s1_grade1_new_candidate_full_guard_v1 as grade1
import direct_splitting_coupled_vector_320_t4_s1_grade2_old_k3_probe_v1 as probe
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
SOLUTION = BASE/'coupled_vector_320_t4_s1_grade1234_exact_selected_candidate_v1.json'
G1 = BASE/'coupled_vector_320_t4_s1_grade1_new_candidate_full_guard_v1.json'
SCALAR = BASE/'coupled_vector_320_theta10_highest_k2_lowtype_v1.json'
OUT = BASE/'coupled_vector_320_t4_s1_grade2_new_candidate_full_guard_v1.json'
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
            if (target & 0xffff).bit_count() != 2:
                continue
            orientation = -1 if (mask & (bit-1)).bit_count() & 1 else 1
            for a, alpha, action in actions[external][beta]:
                re, im = prior.mul(pair, action)
                cell = out[a, alpha, target]
                cell[0] += orientation*re
                cell[1] += orientation*im
                forward += 1
    return forward


def old_group(out, branch, start, stop, terms, spinor, actions, bindings):
    label = '84' if branch.startswith('84') else branch
    path = BASE/f'coupled_vector_320_t4_s0_old_transport_k{2 if branch == "84p" else 3}_{label}_{start}_{stop}_v1.json'
    receipt = json.loads(path.read_text())
    assert receipt['passed'] and receipt['copies'] == list(range(start, stop))
    payload = ROOT/receipt['payload']
    assert sha(payload) == receipt['payload_sha256']
    bindings.update((path, payload))
    with gzip.open(payload, 'rt') as handle:
        rows = json.load(handle)['rows']
    indexed = [(receipt['copies'].index(copy), coefficient)
               for copy, coefficient in terms]
    records = exact_source.combine(rows, indexed)
    assert all(item[3] == 1 for row in records for item in row)
    exts = list(itertools.combinations(range(9), lowering.LENGTHS[label]))
    transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
    source, bound = exact_source.exact_source_column(records, exts, transformed, spinor)
    source_keys = len(source)
    forward = add_image(out, source, actions)
    del source
    print('GROUP', branch, start, stop, len(terms), source_keys, forward,
          len(out), flush=True)
    return {'branch': branch, 'start': start, 'stop': stop, 'terms': len(terms),
            'source_keys': source_keys, 'forward_records': forward,
            'source_assembly_L1_bound': bound}


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    solution = json.loads(SOLUTION.read_text())
    grade1_receipt = json.loads(G1.read_text())
    assert solution['passed'] and grade1_receipt['passed'] and grade1_receipt['full_grade1_zero']
    coefficients = {term['label']: Fraction(*term['coefficient'])
                    for term in solution['nonzero_terms']}
    common = solution['common_integer_multiplier']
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
    out = defaultdict(lambda: [0, 0])
    bindings = {Path(__file__), SOLUTION, G1, SCALAR, phase_path,
                Path(exact_source.__file__), Path(jet.__file__),
                Path(grade1.__file__), Path(probe.__file__)}
    stats = []
    old_k2 = [(copy, common*coefficients[f'old_k2_84p_copy{copy}'])
              for copy in range(13)]
    assert all(value.denominator == 1 for _, value in old_k2)
    stats.append(old_group(out, '84p', 0, 13,
                           [(copy, int(value)) for copy, value in old_k2],
                           spinor, old_actions, bindings))
    highest = json.loads(SCALAR.read_text())
    seed = highest['modules']['scalar']['basis'][0]
    for leg in (0, 1):
        weight = common*coefficients[f'vector_k2_scalar_leg{leg}']
        assert weight.denominator == 1
        records = [[[radical, active, coefficient*int(weight), 1]
                    for radical, active, coefficient in seed]]
        source, bound = exact_source.exact_source_column(
            records, [()], {(): {leg: 1}}, spinor)
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        raw[leg] = c.astype(complex)
        projected, _ = jet.project(raw, dual, metric)
        actions = {leg: [[(a, alpha, old.gaussian(complex(projected[a][alpha, beta])))
                          for a in range(11) for alpha in range(32)
                          if projected[a][alpha, beta]] for beta in range(32)]}
        source_keys = len(source)
        forward = add_image(out, source, actions)
        del source
        stats.append({'branch': 'vector_scalar', 'leg': leg, 'source_keys': source_keys,
                      'forward_records': forward, 'source_assembly_L1_bound': bound})
        print('VECTOR', leg, source_keys, forward, len(out), flush=True)
    for branch, groups in (('36', ((0, 15),)),
                           ('126', ((0, 5), (5, 10), (10, 15), (15, 20), (20, 23)))):
        for start, stop in groups:
            weighted = [(copy, common*coefficients[f'old_k3_{branch}_copy{copy}'])
                        for copy in range(start, stop)]
            assert all(value.denominator == 1 for _, value in weighted)
            stats.append(old_group(out, branch, start, stop,
                                   [(copy, int(value)) for copy, value in weighted],
                                   spinor, old_actions, bindings))
    residual = [[a, alpha, mask, re, im]
                for (a, alpha, mask), (re, im) in sorted(out.items()) if re or im]
    sampled_nonzero = sum(probe.probe_selected(a, alpha, mask)
                          for a, alpha, mask, _, _ in residual)
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s1-grade2-new-candidate-full-guard-payload-v1',
                                 'rows': residual}, separators=(',', ':')).encode())
    report = {
        'schema': 'coupled-vector-320-t4-s1-grade2-new-candidate-full-guard-v1',
        'passed': not residual, 'full_grade2_zero': not residual,
        'integer_source_multiplier': common,
        'groups': stats, 'visited_full_target_keys': len(out),
        'nonzero_full_grade2_rows': len(residual),
        'nonzero_sampled_grade2_rows': sampled_nonzero,
        'payload': str(PAYLOAD.relative_to(ROOT)), 'payload_sha256': sha(PAYLOAD),
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'Full projected grade-two guard for the perturbation of the recorded candidate. Grade three/four, source constraints and irreducibility remain open.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'full_zero': not residual, 'nonzero': len(residual),
                      'sampled_nonzero': sampled_nonzero, 'visited': len(out)}), flush=True)


if __name__ == '__main__':
    main()
