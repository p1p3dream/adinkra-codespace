#!/usr/bin/env python3
"""Exact group image for the joint k3/k4 correction on all 1/256 grade-three rows."""

import argparse
import gzip
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s1_grade2_old_k3_probe_v1 as probe
import direct_splitting_coupled_vector_320_t4_s4_mixed_full_replay_v1 as exact_source
import direct_splitting_coupled_vector_320_t4_s4_selected_defect_v1 as prior
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
JOINT = BASE/'coupled_vector_320_t4_s1_grade23_joint_exact_v1.json'
GUARD = BASE/'coupled_vector_320_t4_s1_grade23_joint_k3_grade2_full_v1.json'
SCALE = 16


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('k', type=int, choices=(3, 4))
    parser.add_argument('branch', choices=('36', '126', '84n'))
    parser.add_argument('start', type=int)
    parser.add_argument('stop', type=int)
    args = parser.parse_args()
    assert (args.k == 3 and args.branch in ('36', '126')) or (
        args.k == 4 and args.branch == '84n')
    joint = json.loads(JOINT.read_text())
    guard = json.loads(GUARD.read_text())
    assert joint['passed'] and guard['passed'] and guard['full_grade2_image_zero']
    assert guard['integer_scale_of_candidate'] == SCALE
    assert guard['joint_solution_denominator'] == joint['integer_multiplier_of_grade3_residual']
    label = '84' if args.branch == '84n' else args.branch
    if args.k == 3:
        transport_path = BASE/f'coupled_vector_320_t4_s0_old_transport_k3_{label}_{args.start}_{args.stop}_v1.json'
        terms = joint['old_k3_terms']
    else:
        transport_path = BASE/f'coupled_vector_320_t4_s1_old_transport_k4_84_{args.start}_{args.stop}_v1.json'
        terms = joint['old_k4_84_terms']
    selected = [(copy, SCALE*item['coefficient'][0])
                for item in terms for k, branch, copy in (item['channel'],)
                if k == args.k and branch == args.branch and
                args.start <= copy < args.stop]
    assert selected
    assert all(item['coefficient'][1] == joint['integer_multiplier_of_grade3_residual']
               for item in terms)
    transport = json.loads(transport_path.read_text())
    assert transport['passed'] and transport['copies'] == list(range(args.start, args.stop))
    transport_payload = ROOT/transport['payload']
    assert sha(transport_payload) == transport['payload_sha256']
    with gzip.open(transport_payload, 'rt') as handle:
        rows = json.load(handle)['rows']
    indexed = [(transport['copies'].index(copy), coefficient)
               for copy, coefficient in selected]
    records = exact_source.combine(rows, indexed)
    assert all(item[3] == 1 for row in records for item in row)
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
    exts = list(itertools.combinations(range(9), lowering.LENGTHS[label]))
    transformed = {ext: old.vector_transport(ext, args.branch) for ext in exts}
    source, assembly_bound = exact_source.exact_source_column(records, exts,
                                                               transformed, spinor)
    out = defaultdict(lambda: [0, 0])
    forward_records = selected_records = 0
    for (ext, mask), source_pair in source.items():
        remaining = mask
        while remaining:
            bit = remaining & -remaining
            beta = bit.bit_length()-1
            remaining ^= bit
            target = mask ^ bit
            if (target & 0xffff).bit_count() != 3:
                continue
            orientation = -1 if (mask & (bit-1)).bit_count() & 1 else 1
            for a, alpha, action in actions[ext][beta]:
                forward_records += 1
                if not probe.probe_selected(a, alpha, target):
                    continue
                re, im = prior.mul(source_pair, action)
                slot = out[a, alpha, target]
                slot[0] += orientation*re
                slot[1] += orientation*im
                selected_records += 1
    residual = [[a, alpha, mask, re, im]
                for (a, alpha, mask), (re, im) in sorted(out.items()) if re or im]
    stem = f'coupled_vector_320_t4_s1_grade3_joint_k{args.k}_{args.branch}_{args.start}_{args.stop}_selected_v1'
    receipt_path = BASE/f'{stem}.json'
    payload_path = BASE/f'{stem}.json.gz'
    assert not receipt_path.exists() and not payload_path.exists()
    with payload_path.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s1-grade3-joint-selected-group-payload-v1',
                                 'rows': residual}, separators=(',', ':')).encode())
    report = {
        'schema': 'coupled-vector-320-t4-s1-grade3-joint-selected-group-v1',
        'passed': True,
        'k': args.k,
        'branch': args.branch,
        'copies': [copy for copy, _ in selected],
        'group': [args.start, args.stop],
        'integer_scale_of_joint_solution': SCALE,
        'joint_solution_denominator': joint['integer_multiplier_of_grade3_residual'],
        'source_terms': len(selected),
        'source_keys': len(source),
        'source_assembly_L1_bound': assembly_bound,
        'forward_records': forward_records,
        'selected_forward_records': selected_records,
        'selected_target_keys_visited': len(out),
        'nonzero_selected_image_keys': len(residual),
        'payload': str(payload_path.relative_to(ROOT)),
        'payload_sha256': sha(payload_path),
        'bindings': {str(path.relative_to(ROOT)): sha(path)
                     for path in (JOINT, GUARD, transport_path,
                                  transport_payload, phase_path,
                                  Path(probe.__file__), Path(__file__))},
        'boundary': 'Exact group image on all 1/256 grade-three rows. Other groups and full target rows are not covered by this receipt.',
    }
    receipt_path.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(receipt_path.relative_to(ROOT)),
                      'sha256': sha(receipt_path), 'nonzero': len(residual),
                      'visited': len(out)}), flush=True)


if __name__ == '__main__':
    main()
