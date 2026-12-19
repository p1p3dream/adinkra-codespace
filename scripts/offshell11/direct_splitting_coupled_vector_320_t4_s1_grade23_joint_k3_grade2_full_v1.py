#!/usr/bin/env python3
"""Full exact grade-two guard for the selected joint k3/k4 solution."""

import gzip
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s4_mixed_full_replay_v1 as exact_source
import direct_splitting_coupled_vector_320_t4_s4_selected_defect_v1 as prior
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
CANDIDATE = BASE/'coupled_vector_320_t4_s1_grade23_joint_exact_v1.json'
OUT = BASE/'coupled_vector_320_t4_s1_grade23_joint_k3_grade2_full_v1.json'
SCALE = 16


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    candidate = json.loads(CANDIDATE.read_text())
    assert candidate['passed'] and candidate['exact_selected_grade2_residual_zero']
    phase_path = ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    old_actions = sextic.projected_actions(gamma, c, metric, dual_gamma)
    actions = {ext: [[(a, alpha, old.gaussian(value))
                      for a, alpha, value in row] for row in rows]
               for ext, rows in old_actions.items()}
    grouped = defaultdict(list)
    for term in candidate['old_k3_terms']:
        k, branch, copy = term['channel']
        assert k == 3 and branch in ('36', '126')
        start = 0 if branch == '36' else copy//5*5
        assert term['coefficient'][1] == candidate['integer_multiplier_of_grade3_residual']
        grouped[branch, start].append((copy, SCALE*term['coefficient'][0]))
    assert set(grouped) == {('36', 0), ('126', 0), ('126', 5),
                            ('126', 10), ('126', 15)}
    out = defaultdict(lambda: [0, 0])
    bindings = {CANDIDATE, phase_path, Path(__file__),
                Path(exact_source.__file__), Path(prior.__file__)}
    source_keys = forward_records = 0
    stats = []
    for (branch, start), terms in sorted(grouped.items()):
        stop = 15 if branch == '36' else min(start+5, 23)
        transport_path = BASE/f'coupled_vector_320_t4_s0_old_transport_k3_{branch}_{start}_{stop}_v1.json'
        transport = json.loads(transport_path.read_text())
        assert transport['passed']
        transport_payload = ROOT/transport['payload']
        assert sha(transport_payload) == transport['payload_sha256']
        with gzip.open(transport_payload, 'rt') as handle:
            rows = json.load(handle)['rows']
        indexed = [(transport['copies'].index(copy), coefficient)
                   for copy, coefficient in terms]
        records = exact_source.combine(rows, indexed)
        assert all(item[3] == 1 for row in records for item in row)
        exts = list(itertools.combinations(range(9), lowering.LENGTHS[branch]))
        transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
        source, bound = exact_source.exact_source_column(records, exts,
                                                          transformed, spinor)
        source_keys += len(source)
        for (ext, mask), source_pair in source.items():
            remaining = mask
            while remaining:
                bit = remaining & -remaining
                beta = bit.bit_length()-1
                remaining ^= bit
                target = mask ^ bit
                if (target & 0xffff).bit_count() != 2:
                    continue
                orientation = -1 if (mask & (bit-1)).bit_count() & 1 else 1
                for a, alpha, action in actions[ext][beta]:
                    re, im = prior.mul(source_pair, action)
                    slot = out[a, alpha, target]
                    slot[0] += orientation*re
                    slot[1] += orientation*im
                    forward_records += 1
        bindings.update((transport_path, transport_payload))
        stats.append({'branch': branch, 'copies': [copy for copy, _ in terms],
                      'source_keys': len(source),
                      'source_assembly_L1_bound': bound})
        print('group', branch, start, 'source', len(source),
              'visited', len(out), flush=True)
        del source
    nonzero_count = 0
    first_nonzero = []
    for key, pair in out.items():
        if pair[0] or pair[1]:
            nonzero_count += 1
            if len(first_nonzero) < 8:
                first_nonzero.append([*key, *pair])
    report = {
        'schema': 'coupled-vector-320-t4-s1-grade23-joint-k3-grade2-full-v1',
        'passed': True,
        'full_grade2_image_zero': nonzero_count == 0,
        'candidate_terms': len(candidate['old_k3_terms']),
        'joint_solution_denominator': candidate['integer_multiplier_of_grade3_residual'],
        'integer_scale_of_candidate': SCALE,
        'source_keys': source_keys,
        'forward_records': forward_records,
        'visited_full_target_keys': len(out),
        'nonzero_full_grade2_image_keys': nonzero_count,
        'first_nonzero': first_nonzero,
        'stats': stats,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'Full grade-two image of the selected joint k3 correction only. Grade-three full target replay, zero-original-residual rows, grade four, vector channels, source constraints and irreducibility remain open.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'zero': nonzero_count == 0,
                      'nonzero': nonzero_count}), flush=True)


if __name__ == '__main__':
    main()
