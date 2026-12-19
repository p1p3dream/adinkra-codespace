#!/usr/bin/env python3
"""Exact selected s^1 or s^2 theta7 third defect from known second lifts."""

import argparse
import gzip
import hashlib
import itertools
import json
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_image as prior
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_theta6_lowering as lowering
import direct_splitting_fourform330_scalar_gate as scalar
import direct_splitting_coupled_vector_320_theta2_third_source_integer_bound_v1 as bound
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
FIXED = BASE/'coupled_vector_320_theta2_second_selected_exact_v1.json'
MIXED = BASE/'coupled_vector_320_transverse_mixed_second_exact_v1.json'
PURE = BASE/'coupled_vector_320_transverse_pure_second_exact_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def mul(x, y):
    return x[0]*y[0]-x[1]*y[1], x[0]*y[1]+x[1]*y[0]


def add(out, key, value):
    if value == (0, 0):
        return
    old = out.get(key, (0, 0))
    new = old[0]+value[0], old[1]+value[1]
    if new == (0, 0):
        out.pop(key, None)
    else:
        out[key] = new


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('power', type=int, choices=(1, 2))
    args = parser.parse_args()
    power = args.power
    out_path = BASE/f'coupled_vector_320_transverse_third_s{power}_defect_v1.json'
    payload_path = BASE/f'coupled_vector_320_transverse_third_s{power}_defect_sparse_v1.json.gz'
    assert not out_path.exists() and not payload_path.exists()
    if power == 1:
        sources = [(FIXED, 'w1'), (MIXED, 'v1')]
    else:
        sources = [(MIXED, 'w1'), (PURE, 'v1')]
    with gzip.open(lowering.PAYLOAD, 'rt') as handle:
        payload = json.load(handle)['modules']
    lower = json.loads(lowering.OUT.read_text())
    labels = json.loads(sextic.OUT.read_text())['source_channel_labels']
    phase = json.loads((ROOT/'docs/11d-offshell-work/P06/'
                        'actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())[
                        'abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = prior.spinor_maps(g, c, phase, cd.charge_dual())
    max_spin = max(bound.norm(complex(*coefficient))
                   for block in spinor for _, coefficient in block)
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    actions = sextic.projected_actions(gamma, c, metric, dual_gamma)
    actions = {ext: [[(a, alpha, prior.gaussian(z)) for a, alpha, z in row]
                     for row in beta] for ext, beta in actions.items()}
    momenta = {'v1': c@g[1], 'w1': c@g[6]}
    pactions = {
        label: [[(rho, prior.gaussian(complex(momentum[beta, rho])))
                 for rho in range(32) if momentum[beta, rho]]
                for beta in range(32)]
        for label, momentum in momenta.items()
    }
    out = {}
    records = selected_records = source_records = 0
    branches = []
    for source_path, momentum_label in sources:
        selected = json.loads(source_path.read_text())
        assert selected['passed']
        paction = pactions[momentum_label]
        terms = selected['nonzero_old_fourform_theta6_terms']
        branch_records = 0
        for step, (j, numerator, denominator) in enumerate(terms, 1):
            branch, degree, copy = labels[j]
            label = branch[:2] if branch.startswith('84') else branch
            index = lower['modules'][label]['copy_labels'].index([degree, copy])
            rows = [row[index] for row in payload[label]]
            assembly = bound.source_bound(rows, branch, 6, max_spin)
            assert assembly['source_L1_accumulation_bound'] < 2**53
            exts = list(itertools.combinations(range(9), lowering.transport.LENGTHS[label]))
            transformed = {ext: prior.vector_transport(ext, branch) for ext in exts}
            source = prior.source_column(rows, exts, transformed, spinor)
            assert 7260 % denominator == 0
            factor = numerator*(7260//denominator)
            source_records += len(source)
            for (ext, mask), value in source.items():
                source_pair = prior.gaussian(value)
                for beta in range(32):
                    for rho, pvalue in paction[beta]:
                        if mask >> rho & 1:
                            continue
                        orientation = -1 if (mask & ((1 << rho)-1)).bit_count() & 1 else 1
                        target = mask | (1 << rho)
                        for a, alpha, action in actions[ext][beta]:
                            records += 1
                            if not sextic.selected(a, alpha, target):
                                continue
                            z = mul(mul(source_pair, pvalue), action)
                            add(out, (a, alpha, target),
                                (factor*orientation*z[0], factor*orientation*z[1]))
                            selected_records += 1
            print(momentum_label, step, len(source), len(out), flush=True)
            branch_records += len(source)
            del source
        branches.append({'second_source': str(source_path.relative_to(ROOT)),
                         'momentum': momentum_label,
                         'terms': len(terms),
                         'source_records': branch_records})
    by_grade = Counter((mask & 0xffff).bit_count() for _, _, mask in out)
    rows = [[a, alpha, mask, re, im]
            for (a, alpha, mask), (re, im) in sorted(out.items())]
    encoded = json.dumps({'schema': f'coupled-transverse-third-s{power}-defect-payload-v1',
                          'integer_scale': 7260*5760,
                          'rows': rows}, separators=(',', ':')).encode()
    with payload_path.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(encoded)
    report = {
        'schema': f'direct-splitting-coupled-vector-320-transverse-third-s{power}-defect-v1',
        'passed': True,
        'branches': branches,
        'integer_scale': 7260*5760,
        'forward_records': records,
        'selected_forward_records': selected_records,
        'source_records': source_records,
        'selected_nonzero_target_keys': len(out),
        'selected_nonzero_by_radical_degree': dict(sorted(by_grade.items())),
        'maximum_absolute_selected_coefficient': max(abs(x)
                                                     for pair in out.values() for x in pair),
        'arithmetic': 'Python arbitrary-precision integer pairs for every selected target accumulator',
        'payload': str(payload_path.relative_to(ROOT)),
        'payload_sha256': sha(payload_path),
        'bindings': {str(p.relative_to(ROOT)): sha(p) for p in
                     (*[x[0] for x in sources], lowering.PAYLOAD,
                      sextic.OUT, Path(bound.__file__), Path(__file__))},
        'boundary': ('Exact selected third-order transverse defect only. '
                     'The correction image, off-sample rows, full lift, '
                     'source constraints and physical quotient are separate.'),
    }
    out_path.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(out_path.relative_to(ROOT)),
                      'sha256': sha(out_path), 'keys': len(out),
                      'radical': dict(sorted(by_grade.items()))}))


if __name__ == '__main__':
    main()
