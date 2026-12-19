#!/usr/bin/env python3
"""Full grade-one replay of the first mixed fourth-order correction."""

import gzip
import hashlib
import itertools
import json
import math
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s4_mixed_full_replay_v1 as exact_source
import direct_splitting_coupled_vector_320_theta2_third_full_forward_v1 as fixed
import direct_splitting_coupled_vector_320_t4_s4_selected_defect_v1 as prior
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
MANIFEST = BASE/'coupled_vector_320_t4_cubic_source_manifest_v1.json'
DEFECT = BASE/'coupled_vector_320_t4_s1_selected_defect_v1.json'
SOLUTION = BASE/'coupled_vector_320_t4_s1_grade1_old_k2_exact_v1.json'
TRANSPORT = BASE/'coupled_vector_320_t4_s0_old_transport_k2_84_0_13_v1.json'
OUT = BASE/'coupled_vector_320_t4_s1_grade1_full_v1.json'
PAYLOAD = OUT.with_suffix('.json.gz')
SCALE = 19


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def add(out, key, pair, sign):
    slot = out[key]
    slot[0] += sign*pair[0]
    slot[1] += sign*pair[1]


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    manifest = json.loads(MANIFEST.read_text())
    selected = json.loads(DEFECT.read_text())
    solution = json.loads(SOLUTION.read_text())
    transport = json.loads(TRANSPORT.read_text())
    assert all(x['passed'] for x in (manifest, selected, solution, transport))
    assert solution['exact_selected_residual_nonzero'] == 0
    defect_payload = ROOT/selected['payload']
    transport_payload = ROOT/transport['payload']
    assert sha(defect_payload) == selected['payload_sha256']
    assert sha(transport_payload) == transport['payload_sha256']
    with gzip.open(defect_payload, 'rt') as handle:
        selected_rows = json.load(handle)['rows']
    selected_grade1 = {(a, alpha, mask): (SCALE*re, SCALE*im)
                       for a, alpha, mask, re, im in selected_rows
                       if (mask & 0xffff).bit_count() == 1}
    assert len(selected_grade1) == 1240
    with gzip.open(transport_payload, 'rt') as handle:
        transport_rows = json.load(handle)['rows']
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
    momentum = c@g[6]
    paction = [[(rho, old.gaussian(complex(momentum[beta, rho])))
                for rho in range(32) if momentum[beta, rho]]
               for beta in range(32)]
    out = defaultdict(lambda: [0, 0])
    defect_image = defaultdict(lambda: [0, 0])
    fixed_terms = [term for term in manifest['terms']['0']
                   if term[0] == 'old' and term[1] == 0]
    assert len(fixed_terms) == 1
    _, k, branch, copy, numerator, denominator = fixed_terms[0]
    weight = SCALE*selected['integer_scale_relative_to_literal_U2']*Fraction(numerator, denominator)
    assert weight.denominator == 1
    cache = {}
    records, receipt_path, payload_path = fixed.theta8_rows(k, '84', copy, cache)
    exts = list(itertools.combinations(range(9), lowering.LENGTHS['84']))
    transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
    scaled = [[[radical, active, int(weight)*value, den]
               for radical, active, value, den in row]
              for row in records]
    assert all(den == 1 for row in scaled for _, _, _, den in row)
    source, assembly_bound = exact_source.exact_source_column(scaled, exts,
                                                                transformed, spinor)
    source_keys = len(source)
    defect_forward = 0
    for (ext, mask), source_pair in source.items():
        for beta, momentum_row in enumerate(paction):
            for rho, pvalue in momentum_row:
                bit = 1 << rho
                if mask & bit:
                    continue
                target = mask | bit
                if (target & 0xffff).bit_count() != 1:
                    continue
                orientation = -1 if (mask & (bit-1)).bit_count() & 1 else 1
                product = prior.mul(source_pair, pvalue)
                for a, alpha, action in actions[ext][beta]:
                    z = prior.mul(product, action)
                    key = (a, alpha, target)
                    add(out, key, z, -orientation)
                    if sextic.selected(a, alpha, target):
                        add(defect_image, key, z, orientation)
                    defect_forward += 1
    actual_selected = {key: tuple(value) for key, value in defect_image.items()
                       if value[0] or value[1]}
    assert actual_selected == selected_grade1
    del source
    weighted = [(item['channel'][2], SCALE*Fraction(*item['coefficient']))
                for item in solution['solution_terms']]
    assert all(value.denominator == 1 for _, value in weighted)
    correction_records = exact_source.combine(transport_rows, weighted)
    assert all(item[3] == 1 for row in correction_records for item in row)
    correction_source, correction_bound = exact_source.exact_source_column(
        correction_records, exts, {ext: old.vector_transport(ext, '84p') for ext in exts},
        spinor)
    correction_keys = len(correction_source)
    correction_forward = 0
    for (ext, mask), source_pair in correction_source.items():
        remaining = mask
        while remaining:
            bit = remaining & -remaining
            beta = bit.bit_length()-1
            remaining ^= bit
            target = mask ^ bit
            if (target & 0xffff).bit_count() != 1:
                continue
            orientation = -1 if (mask & (bit-1)).bit_count() & 1 else 1
            for a, alpha, action in actions[ext][beta]:
                add(out, (a, alpha, target), prior.mul(source_pair, action), orientation)
                correction_forward += 1
    residual = [[a, alpha, mask, re, im]
                for (a, alpha, mask), (re, im) in sorted(out.items()) if re or im]
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s1-grade1-full-payload-v1',
                                 'rows': residual}, separators=(',', ':')).encode())
    bindings = (MANIFEST, DEFECT, defect_payload, SOLUTION, TRANSPORT,
                transport_payload, receipt_path, payload_path, phase_path,
                Path(__file__))
    report = {'schema': 'coupled-vector-320-t4-s1-grade1-full-v1',
              'passed': not residual, 'integer_multiplier_of_selected_defect': SCALE,
              'defect_source_keys': source_keys,
              'correction_source_keys': correction_keys,
              'defect_forward_records': defect_forward,
              'correction_forward_records': correction_forward,
              'visited_full_target_keys': len(out),
              'nonzero_full_grade1_residual_keys': len(residual),
              'exact_selected_defect_replay': True,
              'defect_source_assembly_L1_bound': assembly_bound,
              'correction_source_assembly_L1_bound': correction_bound,
              'payload': str(PAYLOAD.relative_to(ROOT)),
              'payload_sha256': sha(PAYLOAD),
              'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
              'boundary': 'Full grade-one t4s1 replay only. Higher radical grades and the other fourth coefficients remain open.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'full_zero': not residual, 'nonzero': len(residual),
                      'visited': len(out)}), flush=True)


if __name__ == '__main__':
    main()
