#!/usr/bin/env python3
"""Full-coordinate replay of the second fixed-null fourth-order old correction."""

import gzip
import hashlib
import itertools
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s4_mixed_full_replay_v1 as exact_source
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
SOLUTION = BASE/'coupled_vector_320_t4_s0_grade01_joint_exact_v1.json'
PRIOR = BASE/'coupled_vector_320_t4_s0_grade01_old_full_v1.json'
DEFECT = BASE/'coupled_vector_320_t4_s0_defect_full_v1.json'
OUT = BASE/'coupled_vector_320_t4_s0_grade012_joint_full_v1.json'
PAYLOAD = OUT.with_suffix('.json.gz')
MULT = 232


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    receipt = json.loads(path.read_text())
    assert receipt['passed']
    payload = ROOT/receipt['payload']
    assert sha(payload) == receipt['payload_sha256']
    with gzip.open(payload, 'rt') as handle:
        return receipt, payload, json.load(handle)['rows']


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    solution = json.loads(SOLUTION.read_text())
    assert solution['passed'] and solution['exact_selected_grade01_residual_nonzero'] == 0
    prior, prior_payload, prior_rows = read(PRIOR)
    defect, defect_payload, defect_rows = read(DEFECT)
    assert prior['full_grade0_zero'] and prior['integer_scale_multiplier'] == 7
    out = defaultdict(lambda: [0, 0])
    for a, alpha, mask, re, im in prior_rows:
        assert (mask & 0xffff).bit_count() == 1
        out[a, alpha, mask] = [MULT*re, MULT*im]
    for a, alpha, mask, re, im in defect_rows:
        if (mask & 0xffff).bit_count() == 2:
            out[a, alpha, mask] = [-7*MULT*re, -7*MULT*im]
    phase_path = ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    actions = sextic.projected_actions(gamma, c, metric, dual_gamma)
    action_pairs = {ext: [[(a, alpha, old.gaussian(value))
                           for a, alpha, value in row] for row in rows]
                    for ext, rows in actions.items()}
    grouped = defaultdict(list)
    for term in solution['solution_terms']:
        k, branch, _ = term['channel']
        grouped[k, branch].append(term)
    assert set(grouped) == {(1, '126'), (1, '36'), (2, '84n')}
    bindings = [SOLUTION, PRIOR, prior_payload, DEFECT, defect_payload,
                phase_path, Path(__file__)]
    source_keys = forward_records = 0
    stats = []
    for (k, branch), terms in sorted(grouped.items()):
        label = branch[:2] if branch.startswith('84') else branch
        count = {1: {'126': 4, '36': 3}, 2: {'84': 13}}[k][label]
        receipt_path = BASE/f'coupled_vector_320_t4_s0_old_transport_k{k}_{label}_0_{count}_v1.json'
        receipt = json.loads(receipt_path.read_text())
        assert receipt['passed']
        payload_path = ROOT/receipt['payload']
        assert sha(payload_path) == receipt['payload_sha256']
        with gzip.open(payload_path, 'rt') as handle:
            rows = json.load(handle)['rows']
        weighted = [(term['channel'][2], -MULT*Fraction(*term['coefficient']))
                    for term in terms]
        assert all(value.denominator == 1 for _, value in weighted)
        records = exact_source.combine(rows, weighted)
        assert all(item[3] == 1 for row in records for item in row)
        exts = list(itertools.combinations(range(9), lowering.LENGTHS[label]))
        transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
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
        stats.append({'grade': k, 'branch': branch, 'merged_terms': len(terms),
                      'source_keys': len(source),
                      'source_assembly_L1_bound': assembly_bound})
        bindings.extend((receipt_path, payload_path))
        print('group', k, branch, 'source', len(source),
              'visited', len(out), flush=True)
    residual = [[a, alpha, mask, re, im]
                for (a, alpha, mask), (re, im) in sorted(out.items()) if re or im]
    grades = Counter((mask & 0xffff).bit_count() for _, _, mask, _, _ in residual)
    assert set(grades) <= {0, 1, 2}
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s0-grade012-joint-full-payload-v1',
                                 'integer_scale_multiplier_of_original_defect': 7*MULT,
                                 'rows': residual}, separators=(',', ':')).encode())
    report = {'schema': 'coupled-vector-320-t4-s0-grade012-joint-full-v1',
              'passed': True, 'integer_scale_multiplier_of_original_defect': 7*MULT,
              'source_terms': len(solution['solution_terms']),
              'merged_groups': len(grouped), 'source_keys': source_keys,
              'forward_records': forward_records,
              'visited_full_target_keys': len(out),
              'full_nonzero_residual_by_grade': dict(sorted(grades.items())),
              'full_grade01_zero': grades.get(0, 0) == grades.get(1, 0) == 0,
              'exact_integer_source_and_target': True,
              'stats': stats,
              'payload': str(PAYLOAD.relative_to(ROOT)),
              'payload_sha256': sha(PAYLOAD),
              'bindings': {str(path.relative_to(ROOT)): sha(path)
                           for path in bindings},
              'boundary': 'Full-coordinate replay of the selected-derived second old correction. A nonzero grade-two residual is not a no-go; vector and higher-grade old channels remain available.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'grades': dict(sorted(grades.items())),
                      'grade01_zero': report['full_grade01_zero']}, sort_keys=True))


if __name__ == '__main__':
    main()
