#!/usr/bin/env python3
"""Joint grade-eight/nine correction pulled back to recorded grade-seven keys."""

import gzip
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s4_old_grade8_image_batch_v1 as image_code

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
OLD = BASE/'coupled_vector_320_t4_s4_old_grade8_screen_v1.json'
JOINT = BASE/'coupled_vector_320_t4_s4_old_grade89_joint_v1.json'
BASELINE = BASE/'coupled_vector_320_t4_s4_grade7_spill_v1.json'
TRANSPORT = BASE/'coupled_vector_320_t4_theta10_old_transport_k8_84_0_13_v1.json'
OUT = BASE/'coupled_vector_320_t4_s4_grade7_joint_restricted_v1.json'
PAYLOAD = BASE/'coupled_vector_320_t4_s4_grade7_joint_restricted_v1.json.gz'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    old = json.loads(OLD.read_text())
    joint = json.loads(JOINT.read_text())
    baseline = json.loads(BASELINE.read_text())
    transport = json.loads(TRANSPORT.read_text())
    assert all(x['passed'] for x in (old, joint, baseline, transport))
    old_terms = {(item[1], item[2], item[3]): Fraction(item[4], item[5])
                 for item in old['exact_solution_terms']}
    new_terms = {(item[1], item[2], item[3]): Fraction(item[4], item[5])
                 for item in joint['exact_solution_terms']}
    differences = {key: new_terms.get(key, 0)-old_terms.get(key, 0)
                   for key in set(old_terms)|set(new_terms)}
    differences = {key: value for key, value in differences.items()
                   if value and key[0] == 8}
    assert len(differences) == 6
    assert all(k == 8 and branch == '84p' for k, branch, _ in differences)
    assert all((12*value).denominator == 1 for value in differences.values())
    baseline_payload = ROOT/baseline['payload']
    transport_payload = ROOT/transport['payload']
    assert sha(baseline_payload) == baseline['payload_sha256']
    assert sha(transport_payload) == transport['payload_sha256']
    with gzip.open(baseline_payload, 'rt') as handle:
        baseline_data = json.load(handle)
    baseline_rows = baseline_data['rows']
    with gzip.open(transport_payload, 'rt') as handle:
        abstract = json.load(handle)['rows']
    out = {(a, alpha, mask): [re, im]
           for a, alpha, mask, re, im in baseline_rows}
    keys = set(out)
    masks = {mask for _, _, mask in keys}
    allowed = {mask | (1 << beta) for mask in masks
               for beta in range(32) if not mask >> beta & 1
               and ((mask | (1 << beta)) & 0xffff).bit_count() == 8}
    phase_path = ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = image_code.scalar.frame()
    spinor = image_code.prior.spinor_maps(g, c, phase, image_code.cd.charge_dual())
    max_spin = max(image_code.bound.norm(complex(*value))
                   for block in spinor for _, value in block)
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    actions = image_code.sextic.projected_actions(gamma, c, metric, dual_gamma)
    max_action = max(image_code.bound.norm(value) for rows in actions.values()
                     for row in rows for _, _, value in row)
    exts = list(itertools.combinations(range(9), image_code.lower.LENGTHS['84']))
    transformed = {ext: image_code.prior.vector_transport(ext, '84p') for ext in exts}
    stats = []
    for (_, _, copy), value in sorted(differences.items()):
        records = [row[transport['copies'].index(copy)] for row in abstract]
        assembly = image_code.bound.source_bound(records, '84p', 10, max_spin)
        source = image_code.filtered.filtered_source(records, exts, transformed, spinor, allowed)
        target_bound = sum(image_code.bound.norm(z) for z in source.values())*max_action
        assert assembly['source_L1_accumulation_bound'] < 2**53
        assert target_bound < 2**53
        column = image_code.screen.image(source, actions, keys, masks)
        factor = int(12*value)
        for key, (re, im) in column.items():
            out[key][0] += factor*re
            out[key][1] += factor*im
        stats.append({'copy': copy, 'integer_factor': factor,
                      'filtered_source_support': len(source),
                      'restricted_image_support': len(column),
                      'source_assembly_L1_bound': assembly['source_L1_accumulation_bound'],
                      'target_intermediate_L1_bound': target_bound})
        print('delta', copy, len(source), len(column), flush=True)
    residual = [[a, alpha, mask, re, im]
                for (a, alpha, mask), (re, im) in sorted(out.items()) if re or im]
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s4-grade7-joint-restricted-payload-v1',
                                 'integer_scale': baseline_data['integer_scale'],
                                 'rows': residual}, separators=(',', ':')).encode())
    report = {'schema': 'coupled-vector-320-t4-s4-grade7-joint-restricted-v1',
              'passed': True, 'baseline_keys': len(keys),
              'changed_grade8_source_terms': len(differences),
              'nonzero_restricted_grade7_keys': len(residual),
              'stats': stats, 'payload': str(PAYLOAD.relative_to(ROOT)),
              'payload_sha256': sha(PAYLOAD),
              'bindings': {str(path.relative_to(ROOT)): sha(path)
                           for path in (OLD, JOINT, BASELINE, TRANSPORT,
                                        baseline_payload, transport_payload,
                                        phase_path, Path(__file__))},
              'boundary': 'Updated joint-correction residual only on the 9,285 previously nonzero selected grade-seven keys. New off-support grade-seven spill is not tested.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'nonzero_restricted_grade7': len(residual)}))


if __name__ == '__main__':
    main()
