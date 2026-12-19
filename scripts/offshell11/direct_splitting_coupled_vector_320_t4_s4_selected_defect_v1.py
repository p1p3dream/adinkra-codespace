#!/usr/bin/env python3
"""Exact selected theta-nine defect for the pure fourth-order transverse term."""

import gzip
import hashlib
import itertools
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_theta2_third_source_integer_bound_v1 as bound
import direct_splitting_fourform330_d1_320_theta4_image as prior
import direct_splitting_fourform330_d1_320_theta4_lowering as lower
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
MANIFEST = BASE/'coupled_vector_320_t4_s4_source_manifest_v1.json'
OUT = BASE/'coupled_vector_320_t4_s4_selected_defect_v1.json'
PAYLOAD = BASE/'coupled_vector_320_t4_s4_selected_defect_v1.json.gz'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def mul(a, b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]


def theta8_rows(k, label, copy, cache):
    if k == 7:
        stem = f'coupled_third_old_theta8_transport_k1_{label}_v1'
    elif k == 6 and label == '84':
        stem = 'theta8_transport_k2_84_'+('0_4' if copy < 4 else '4_8')
    else:
        raise AssertionError((k, label, copy))
    if stem not in cache:
        receipt_path = BASE/f'{stem}.json'
        receipt = json.loads(receipt_path.read_text())
        payload_path = ROOT/receipt['payload']
        assert receipt['passed'] and sha(payload_path) == receipt['payload_sha256']
        with gzip.open(payload_path, 'rt') as handle:
            payload = json.load(handle)['rows']
        cache[stem] = (receipt, payload, receipt_path, payload_path)
    receipt, payload, receipt_path, payload_path = cache[stem]
    index = receipt['copies'].index(copy)
    return [[[active, radical, value, denominator]
             for radical, active, value, denominator in row[index]]
            for row in payload], receipt_path, payload_path


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    manifest = json.loads(MANIFEST.read_text())
    assert manifest['passed'] and manifest['total_terms'] == 15
    assert manifest['common_integer_scale'] == 60
    phase_path = ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = prior.spinor_maps(g, c, phase, cd.charge_dual())
    max_spin = max(bound.norm(complex(*value)) for block in spinor for _, value in block)
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    actions = sextic.projected_actions(gamma, c, metric, dual_gamma)
    action_pairs = {ext: [[(a, alpha, prior.gaussian(value))
                           for a, alpha, value in row] for row in rows]
                    for ext, rows in actions.items()}
    momentum = c@g[6]
    paction = [[(rho, prior.gaussian(complex(momentum[beta, rho])))
                for rho in range(32) if momentum[beta, rho]]
               for beta in range(32)]
    out = defaultdict(lambda: [0, 0])
    cache = {}
    bindings = [MANIFEST, phase_path, Path(__file__)]
    source_records = forward_records = selected_records = 0
    max_assembly_bound = 0
    by_source = []
    for step, (k, branch, copy, numerator, denominator) in enumerate(manifest['terms'], 1):
        label = branch[:2] if branch.startswith('84') else branch
        rows, receipt_path, payload_path = theta8_rows(k, label, copy, cache)
        bindings.extend((receipt_path, payload_path))
        assembly = bound.source_bound(rows, branch, 8, max_spin)
        max_assembly_bound = max(max_assembly_bound, assembly['source_L1_accumulation_bound'])
        assert assembly['source_L1_accumulation_bound'] < 2**53
        exts = list(itertools.combinations(range(9), lower.LENGTHS[label]))
        transformed = {ext: prior.vector_transport(ext, branch) for ext in exts}
        source = prior.source_column(rows, exts, transformed, spinor)
        assert 60 % denominator == 0
        factor = numerator*(60//denominator)
        assert factor
        source_records += len(source)
        for (ext, mask), value in source.items():
            source_pair = prior.gaussian(value)
            for beta, momentum_row in enumerate(paction):
                for rho, pvalue in momentum_row:
                    bit = 1 << rho
                    if mask & bit:
                        continue
                    orientation = -1 if (mask & (bit-1)).bit_count() & 1 else 1
                    target = mask | bit
                    product = mul(source_pair, pvalue)
                    for a, alpha, action in action_pairs[ext][beta]:
                        forward_records += 1
                        if not sextic.selected(a, alpha, target):
                            continue
                        selected_records += 1
                        re, im = mul(product, action)
                        row = out[a, alpha, target]
                        row[0] += factor*orientation*re
                        row[1] += factor*orientation*im
        by_source.append({'grade': k, 'branch': branch, 'copy': copy,
                          'source_keys': len(source), 'integer_factor': factor})
        print('term', step, '/', len(manifest['terms']), 'source', len(source),
              'selected_keys', len(out), flush=True)
        del source
    rows = [[a, alpha, mask, re, im]
            for (a, alpha, mask), (re, im) in sorted(out.items()) if re or im]
    grades = Counter((mask & 0xffff).bit_count() for _, _, mask, _, _ in rows)
    assert set(grades) <= {6, 7, 8}
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s4-selected-defect-payload-v1',
                                 'integer_scale': 60*8*165*5760,
                                 'selection_rule': 'splitmix64 target key residue zero modulo 32',
                                 'rows': rows}, separators=(',', ':')).encode())
    report = {'schema': 'coupled-vector-320-t4-s4-selected-defect-v1',
              'passed': True,
              'common_integer_scale': 60*8*165*5760,
              'source_terms': len(manifest['terms']),
              'source_records': source_records,
              'forward_records': forward_records,
              'selected_forward_records': selected_records,
              'selected_target_coordinate_keys_visited': len(out),
              'selected_nonzero_target_keys': len(rows),
              'selected_nonzero_by_radical_grade': dict(sorted(grades.items())),
              'max_source_assembly_L1_bound': max_assembly_bound,
              'exact_integer_target_accumulation': True,
              'source_stats': by_source,
              'payload': str(PAYLOAD.relative_to(ROOT)),
              'payload_sha256': sha(PAYLOAD),
              'bindings': {str(path.relative_to(ROOT)): sha(path) for path in set(bindings)},
              'boundary': 'This computes only selected coordinates of the pure t4 s4 projected defect. No theta10 correction image, full fourth-order equation, source constraint or physical quotient is tested.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'selected_nonzero': len(rows), 'grades': dict(sorted(grades.items()))}))


if __name__ == '__main__':
    main()
