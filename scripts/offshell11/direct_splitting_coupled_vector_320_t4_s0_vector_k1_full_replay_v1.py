#!/usr/bin/env python3
"""Full-coordinate exact-integer replay of the selected t4s0 vector repair."""

import gzip
import hashlib
import itertools
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s4_mixed_full_replay_v1 as exact_source
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_type768_physical_source as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
SOLUTION = BASE/'coupled_vector_320_t4_s0_vector_k1_joint_exact_v1.json'
DEFECT = BASE/'coupled_vector_320_t4_s0_grade012_joint_full_v1.json'
VECTOR = BASE/'coupled_vector_320_theta10_vector_descent_k1_v1.json'
OUT = BASE/'coupled_vector_320_t4_s0_vector_k1_full_replay_v1.json'
PAYLOAD = OUT.with_suffix('.json.gz')
SCALE = 375


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    solution = json.loads(SOLUTION.read_text())
    defect = json.loads(DEFECT.read_text())
    vector = json.loads(VECTOR.read_text())
    assert all(item['passed'] for item in (solution, defect, vector))
    assert solution['exact_selected_residual_nonzero'] == 0
    assert defect['full_grade01_zero'] and vector['copies'] == 2
    defect_payload = ROOT/defect['payload']
    vector_payload = ROOT/vector['payload']
    assert sha(defect_payload) == defect['payload_sha256']
    assert sha(vector_payload) == vector['payload_sha256']
    with gzip.open(defect_payload, 'rt') as handle:
        defect_rows = json.load(handle)['rows']
    with gzip.open(vector_payload, 'rt') as handle:
        vector_rows = json.load(handle)['rows']
    out = defaultdict(lambda: [0, 0])
    for a, alpha, mask, re, im in defect_rows:
        out[a, alpha, mask] = [-SCALE*re, -SCALE*im]
    phase_path = ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    old_actions = sextic.projected_actions(gamma, c, metric, dual_gamma)
    vector_actions = {}
    for axis in range(2, 11):
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        raw[axis] = c.astype(complex)
        projected, _ = jet.project(raw, dual_gamma, metric)
        vector_actions[axis] = [[(a, alpha, complex(projected[a][alpha, beta]))
                                 for a in range(11) for alpha in range(32)
                                 if projected[a][alpha, beta]] for beta in range(32)]
    action_pairs = {ext: [[(a, alpha, old.gaussian(value))
                           for a, alpha, value in row] for row in rows]
                    for ext, rows in old_actions.items()}
    action_pairs.update({ext: [[(a, alpha, old.gaussian(value))
                                for a, alpha, value in row] for row in rows]
                         for ext, rows in vector_actions.items()})
    grouped = defaultdict(list)
    for item in solution['solution_terms']:
        channel = item['channel']
        grouped[channel[0], channel[1], channel[2]].append(item)
    assert set(grouped) == {('old', 0, '84p'), ('old', 1, '126'),
                            ('old', 1, '36'), ('old', 2, '84n'),
                            ('vector9', 1, 0)}
    source_keys = forward_records = 0
    stats = []
    bindings = [SOLUTION, DEFECT, defect_payload, VECTOR, vector_payload,
                phase_path, Path(__file__)]
    for (kind, k, branch), terms in sorted(grouped.items()):
        weighted = [(item['channel'][3] if kind == 'old' else item['channel'][2],
                     SCALE*Fraction(*item['coefficient']))
                    for item in terms]
        assert all(value.denominator == 1 for _, value in weighted)
        if kind == 'old':
            label = branch[:2] if branch.startswith('84') else branch
            count = {0: {'84': 1}, 1: {'126': 4, '36': 3},
                     2: {'84': 13}}[k][label]
            receipt_path = BASE/f'coupled_vector_320_t4_s0_old_transport_k{k}_{label}_0_{count}_v1.json'
            receipt = json.loads(receipt_path.read_text())
            assert receipt['passed']
            payload_path = ROOT/receipt['payload']
            assert sha(payload_path) == receipt['payload_sha256']
            with gzip.open(payload_path, 'rt') as handle:
                rows = json.load(handle)['rows']
            records = exact_source.combine(rows, weighted)
            exts = list(itertools.combinations(range(9), lowering.LENGTHS[label]))
            transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
            bindings.extend((receipt_path, payload_path))
        else:
            assert k == 1 and branch == 0 and len(terms) == 1
            records = exact_source.combine(vector_rows, weighted)
            exts = [(i,) for i in range(9)]
            transformed = {ext: {2+axis: value
                                 for axis, value in adapter.vector_numerators(ext[0])}
                           for ext in exts}
        assert all(item[3] == 1 for row in records for item in row)
        source, assembly_bound = exact_source.exact_source_column(
            records, exts, transformed, spinor)
        source_keys += len(source)
        for (ext, mask), source_pair in source.items():
            remaining = mask
            while remaining:
                bit = remaining & -remaining
                beta = bit.bit_length()-1
                remaining ^= bit
                target = mask ^ bit
                orientation = -1 if (mask & (bit-1)).bit_count() & 1 else 1
                for a, alpha, action in action_pairs[ext][beta]:
                    forward_records += 1
                    re, im = exact_source.prior.mul(source_pair, action)
                    slot = out[a, alpha, target]
                    slot[0] += orientation*re
                    slot[1] += orientation*im
        stats.append({'kind': kind, 'grade': k, 'branch': branch,
                      'merged_terms': len(terms), 'source_keys': len(source),
                      'source_assembly_L1_bound': assembly_bound})
        print('group', kind, k, branch, 'source', len(source),
              'visited', len(out), flush=True)
        del source
    residual = [[a, alpha, mask, re, im]
                for (a, alpha, mask), (re, im) in sorted(out.items()) if re or im]
    grades = Counter((mask & 0xffff).bit_count() for _, _, mask, _, _ in residual)
    assert set(grades) <= {0, 1, 2}
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s0-vector-k1-full-replay-payload-v1',
                                 'integer_scale_multiplier_of_original_defect':
                                 SCALE*defect['integer_scale_multiplier_of_original_defect'],
                                 'rows': residual}, separators=(',', ':')).encode())
    report = {'schema': 'coupled-vector-320-t4-s0-vector-k1-full-replay-v1',
              'passed': True,
              'integer_scale_multiplier_of_original_defect':
              SCALE*defect['integer_scale_multiplier_of_original_defect'],
              'source_terms': len(solution['solution_terms']),
              'merged_groups': len(grouped), 'source_keys': source_keys,
              'forward_records': forward_records,
              'visited_full_target_keys': len(out),
              'full_nonzero_residual_by_grade': dict(sorted(grades.items())),
              'full_residual_zero': not residual,
              'exact_integer_source_and_target': True,
              'stats': stats, 'payload': str(PAYLOAD.relative_to(ROOT)),
              'payload_sha256': sha(PAYLOAD),
              'bindings': {str(path.relative_to(ROOT)): sha(path)
                           for path in set(bindings)},
              'boundary': 'Full projected t4s0 coordinate replay for one fixed lower-order representative. Other fourth coefficients, source constraints, physical quotient, off-shell equations and irreducibility remain open.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'grades': dict(sorted(grades.items())),
                      'full_residual_zero': not residual}), flush=True)


if __name__ == '__main__':
    main()
