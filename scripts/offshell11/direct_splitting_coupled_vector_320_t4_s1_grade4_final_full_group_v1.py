#!/usr/bin/env python3
"""Full grade-four image of one merged old/new correction group."""

import argparse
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
JOINT = BASE/'coupled_vector_320_t4_s1_grade23_joint_exact_v1.json'
GRADE3 = BASE/'coupled_vector_320_t4_s1_grade3_new_candidate_full_reduce_v1.json'
SELECTED = BASE/'coupled_vector_320_t4_s1_grade4_new_candidate_selected_reduce_v1.json'
DEFECT = BASE/'coupled_vector_320_t4_s1_grade4_full_defect_v1.json'
K4_SCALAR = BASE/'coupled_vector_320_theta10_highest_k4_scalar_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def add_image(out, source, actions, grade):
    forward = 0
    for (external, mask), pair in source.items():
        assert (mask & 0xffff).bit_count() == grade
        remaining = mask
        while remaining:
            bit = remaining & -remaining
            beta = bit.bit_length()-1
            remaining ^= bit
            target = mask ^ bit
            if (target & 0xffff).bit_count() != 4:
                continue
            orientation = -1 if (mask & (bit-1)).bit_count() & 1 else 1
            for a, alpha, action in actions[external][beta]:
                re, im = prior.mul(pair, action)
                slot = out[a, alpha, target]
                slot[0] += orientation*re
                slot[1] += orientation*im
                forward += 1
    return forward


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('k', type=int, choices=(4,))
    parser.add_argument('branch', choices=('84n', 'vector_scalar'))
    parser.add_argument('start', type=int)
    parser.add_argument('stop', type=int)
    args = parser.parse_args()
    assert args.k == 4 and args.branch in ('84n', 'vector_scalar')
    solution = json.loads(SOLUTION.read_text())
    assert solution['passed'] and solution['selected_rows_zero']
    joint = json.loads(JOINT.read_text())
    grade3 = json.loads(GRADE3.read_text())
    selected = json.loads(SELECTED.read_text())
    defect = json.loads(DEFECT.read_text())
    assert joint['passed'] and grade3['passed'] and grade3['full_grade3_zero']
    assert selected['passed'] and selected['selected_grade4_zero']
    assert defect['passed'] and defect['selected_grade4_restriction_matches_prior']
    assert joint['integer_multiplier_of_grade3_residual'] == 921024
    old_joint = {item['channel'][2]: item['coefficient'][0]
                 for item in joint['old_k4_84_terms']
                 if item['channel'][:2] == [4, '84n']}
    assert len(old_joint) == 30
    assert all(item['coefficient'][1] == 921024
               for item in joint['old_k4_84_terms'])
    coefficients = {term['label']: Fraction(*term['coefficient'])
                    for term in solution['nonzero_terms']}
    common = solution['common_integer_multiplier']
    phase_path = ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    assert all(0 <= label < 16 for label, _ in spinor[0])
    assert all(16 <= label < 32 for label, _ in spinor[1])
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual = [c @ x @ (-c) for x in gamma]
    out = defaultdict(lambda: [0, 0])
    bindings = {Path(__file__), SOLUTION, JOINT, GRADE3, SELECTED, DEFECT,
                phase_path, Path(exact_source.__file__), Path(jet.__file__)}
    source_keys = forward = bound = terms = 0
    if args.branch == 'vector_scalar':
        assert args.stop == args.start+1 and args.start in (0, 1)
        high = json.loads(K4_SCALAR.read_text())
        assert high['passed'] and high['multiplicity'] == 2
        bindings.add(K4_SCALAR)
        seed = high['basis'][args.start]
        for leg in (0, 1):
            name = f'vector_k4_scalar_copy{args.start}_leg{leg}'
            weight = common*coefficients[name]
            assert weight.denominator == 1
            records = [[[radical, active, coefficient*int(weight), 1]
                        for radical, active, coefficient in seed]]
            source, source_bound = exact_source.exact_source_column(
                records, [()], {(): {leg: 1}}, spinor)
            raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
            raw[leg] = c.astype(complex)
            projected, _ = jet.project(raw, dual, metric)
            actions = {leg: [[(a, alpha, old.gaussian(complex(projected[a][alpha, beta])))
                              for a in range(11) for alpha in range(32)
                              if projected[a][alpha, beta]] for beta in range(32)]}
            source_keys += len(source)
            bound += source_bound
            forward += add_image(out, source, actions, 4)
            terms += 1
            del source
            print('LEG', leg, 'visited', len(out), flush=True)
    else:
        label = '84' if args.branch == '84n' else args.branch
        prefix = 's1' if args.k == 4 else 's0'
        transport_path = BASE/f'coupled_vector_320_t4_{prefix}_old_transport_k{args.k}_{label}_{args.start}_{args.stop}_v1.json'
        transport = json.loads(transport_path.read_text())
        assert transport['passed'] and transport['copies'] == list(range(args.start, args.stop))
        transport_payload = ROOT/transport['payload']
        assert sha(transport_payload) == transport['payload_sha256']
        bindings.update((transport_path, transport_payload))
        with gzip.open(transport_payload, 'rt') as handle:
            rows = json.load(handle)['rows']
        indexed = []
        for copy in range(args.start, args.stop):
            name = f'old_k{args.k}_{args.branch}_copy{copy}'
            weight = common*16*old_joint.get(copy, 0)
            if name in coefficients:
                new_weight = common*coefficients[name]
                scale_path = BASE/f'coupled_vector_320_t4_s1_k4_old_{args.branch}_copy{copy}_targeted4_v1.json'
                scale_receipt = json.loads(scale_path.read_text())
                assert scale_receipt['passed']
                weight += new_weight*scale_receipt['integer_source_scale']
                bindings.add(scale_path)
            if not weight:
                continue
            assert weight.denominator == 1
            indexed.append((transport['copies'].index(copy), int(weight)))
        assert indexed
        terms = len(indexed)
        records = exact_source.combine(rows, indexed)
        assert all(item[3] == 1 for row in records for item in row)
        exts = list(itertools.combinations(range(9), lowering.LENGTHS[label]))
        transformed = {ext: old.vector_transport(ext, args.branch) for ext in exts}
        source, bound = exact_source.exact_source_column(
            records, exts, transformed, spinor)
        projected = sextic.projected_actions(gamma, c, metric, dual)
        actions = {ext: [[(a, alpha, old.gaussian(value))
                          for a, alpha, value in row] for row in rowset]
                   for ext, rowset in projected.items()}
        source_keys = len(source)
        forward = add_image(out, source, actions, args.k)
        del source
    image = [[a, alpha, mask, re, im]
             for (a, alpha, mask), (re, im) in sorted(out.items()) if re or im]
    stem = (f'coupled_vector_320_t4_s1_grade4_final_'
            f'k{args.k}_{args.branch}_{args.start}_{args.stop}_full_v1')
    receipt_path, payload_path = BASE/f'{stem}.json', BASE/f'{stem}.json.gz'
    assert not receipt_path.exists() and not payload_path.exists()
    with payload_path.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s1-grade4-final-full-group-payload-v1',
                                 'rows': image}, separators=(',', ':')).encode())
    report = {
        'schema': 'coupled-vector-320-t4-s1-grade4-final-full-group-v1',
        'passed': True, 'k': args.k, 'branch': args.branch,
        'group': [args.start, args.stop], 'source_terms': terms,
        'integer_source_multiplier': common, 'source_keys': source_keys,
        'source_assembly_L1_bound': bound, 'forward_records': forward,
        'visited_full_grade4_target_keys': len(out),
        'nonzero_full_grade4_image_keys': len(image),
        'payload': str(payload_path.relative_to(ROOT)),
        'payload_sha256': sha(payload_path),
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'One exact full-target grade-four image of merged baseline and new corrections. The combined equation and irreducibility require separate tests.',
    }
    receipt_path.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(receipt_path.relative_to(ROOT)),
                      'sha256': sha(receipt_path), 'nonzero': len(image),
                      'visited': len(out), 'forward': forward}), flush=True)


if __name__ == '__main__':
    main()
