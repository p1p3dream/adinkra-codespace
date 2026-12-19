#!/usr/bin/env python3
"""Full grade-two residual after the exact first mixed fourth correction."""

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
import direct_splitting_coupled_vector_320_theta2_third_full_forward_v1 as fixed
import direct_splitting_coupled_vector_320_transverse_third_offsample_probe_v1 as probe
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
OUT = BASE/'coupled_vector_320_t4_s1_grade2_full_v1.json'
PAYLOAD = OUT.with_suffix('.json.gz')
SCALE = 19


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    manifest = json.loads(MANIFEST.read_text())
    defect_receipt = json.loads(DEFECT.read_text())
    solution = json.loads(SOLUTION.read_text())
    transport = json.loads(TRANSPORT.read_text())
    assert all(item['passed'] for item in (manifest, defect_receipt,
                                            solution, transport))
    defect_payload = ROOT/defect_receipt['payload']
    transport_payload = ROOT/transport['payload']
    assert sha(defect_payload) == defect_receipt['payload_sha256']
    assert sha(transport_payload) == transport['payload_sha256']
    with gzip.open(defect_payload, 'rt') as handle:
        selected_rows = json.load(handle)['rows']
    selected_grade2 = {(a, alpha, mask): (SCALE*re, SCALE*im)
                       for a, alpha, mask, re, im in selected_rows
                       if (mask & 0xffff).bit_count() == 2}
    assert len(selected_grade2) == 73326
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
    momenta = {'v1': c@g[1], 'w1': c@g[6]}
    paction = {name: [[(rho, old.gaussian(complex(matrix[beta, rho])))
                       for rho in range(32) if matrix[beta, rho]]
                      for beta in range(32)]
               for name, matrix in momenta.items()}
    groups = defaultdict(list)
    for power, axis, grade in ((1, 'v1', 2), (0, 'w1', 1)):
        for kind, k, branch, copy, numerator, denominator in manifest['terms'][str(power)]:
            if kind == 'old' and k == grade:
                groups[power, axis, k, branch].append((copy, Fraction(numerator, denominator)))
    assert {key: len(value) for key, value in groups.items()} == {
        (1, 'v1', 2, '84p'): 8, (0, 'w1', 1, '126'): 4,
        (0, 'w1', 1, '36'): 3}
    out = defaultdict(lambda: [0, 0])
    selected_image = defaultdict(lambda: [0, 0])
    cache = {}
    bindings = {MANIFEST, DEFECT, defect_payload, SOLUTION, TRANSPORT,
                transport_payload, phase_path, Path(__file__)}
    source_keys = forward_records = 0
    stats = []
    for (power, axis, k, branch), terms in sorted(groups.items()):
        label = branch[:2] if branch.startswith('84') else branch
        exts = list(itertools.combinations(range(9), lowering.LENGTHS[label]))
        transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
        combined = [defaultdict(Fraction) for _ in exts]
        for copy, coefficient in terms:
            if power == 0:
                rows, receipt_path, payload_path = fixed.theta8_rows(k, label, copy, cache)
                bindings.update((receipt_path, payload_path))
            else:
                rows = probe.transport_rows(1, k, branch, copy, cache, bindings)
            weight = SCALE*defect_receipt['integer_scale_relative_to_literal_U2']*coefficient
            assert weight.denominator == 1
            for slot, row in enumerate(rows):
                for radical, active, numerator, denominator in row:
                    combined[slot][tuple(radical), tuple(active)] += weight*Fraction(numerator, denominator)
        records = [[[list(radical), list(active), value.numerator, value.denominator]
                    for (radical, active), value in sorted(row.items()) if value]
                   for row in combined]
        assert all(item[3] == 1 for row in records for item in row)
        source, assembly_bound = exact_source.exact_source_column(records, exts,
                                                                    transformed, spinor)
        source_keys += len(source)
        for (ext, mask), source_pair in source.items():
            for beta, momentum_row in enumerate(paction[axis]):
                for rho, pvalue in momentum_row:
                    bit = 1 << rho
                    if mask & bit:
                        continue
                    target = mask | bit
                    if (target & 0xffff).bit_count() != 2:
                        continue
                    orientation = -1 if (mask & (bit-1)).bit_count() & 1 else 1
                    product = prior.mul(source_pair, pvalue)
                    for a, alpha, action in actions[ext][beta]:
                        z = prior.mul(product, action)
                        key = (a, alpha, target)
                        slot = out[key]
                        slot[0] -= orientation*z[0]
                        slot[1] -= orientation*z[1]
                        if sextic.selected(a, alpha, target):
                            check = selected_image[key]
                            check[0] += orientation*z[0]
                            check[1] += orientation*z[1]
                        forward_records += 1
        stats.append({'power': power, 'axis': axis, 'grade': k,
                      'branch': branch, 'merged_terms': len(terms),
                      'source_keys': len(source),
                      'source_assembly_L1_bound': assembly_bound})
        print('defect', axis, k, branch, len(source), len(out), flush=True)
        del source
    actual_selected = {key: tuple(value) for key, value in selected_image.items()
                       if value[0] or value[1]}
    assert actual_selected == selected_grade2
    exts = list(itertools.combinations(range(9), lowering.LENGTHS['84']))
    weighted = [(item['channel'][2], SCALE*Fraction(*item['coefficient']))
                for item in solution['solution_terms']]
    assert all(value.denominator == 1 for _, value in weighted)
    correction_records = exact_source.combine(transport_rows, weighted)
    correction_source, correction_bound = exact_source.exact_source_column(
        correction_records, exts,
        {ext: old.vector_transport(ext, '84p') for ext in exts}, spinor)
    correction_keys = len(correction_source)
    correction_forward = 0
    for (ext, mask), source_pair in correction_source.items():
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
                correction_forward += 1
    residual = [[a, alpha, mask, re, im]
                for (a, alpha, mask), (re, im) in sorted(out.items()) if re or im]
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s1-grade2-full-payload-v1',
                                 'rows': residual}, separators=(',', ':')).encode())
    report = {'schema': 'coupled-vector-320-t4-s1-grade2-full-v1',
              'passed': True, 'grade2_zero': not residual,
              'integer_multiplier_of_selected_defect': SCALE,
              'defect_source_keys': source_keys,
              'correction_source_keys': correction_keys,
              'defect_forward_records': forward_records,
              'correction_forward_records': correction_forward,
              'visited_full_target_keys': len(out),
              'nonzero_full_grade2_residual_keys': len(residual),
              'exact_selected_defect_replay': True,
              'defect_source_stats': stats,
              'correction_source_assembly_L1_bound': correction_bound,
              'payload': str(PAYLOAD.relative_to(ROOT)),
              'payload_sha256': sha(PAYLOAD),
              'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
              'boundary': 'Full grade-two residual after first t4s1 correction. A nonzero spill is not an obstruction. Higher grades and other fourth coefficients remain open.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'grade2_zero': not residual, 'nonzero': len(residual),
                      'visited': len(out)}), flush=True)


if __name__ == '__main__':
    main()
