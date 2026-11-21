#!/usr/bin/env python3
"""Exact off-sample target-row probe of a mixed third selected solution."""
import argparse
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
import direct_splitting_coupled_vector_320_third_old_theta8_k2k3_selected_batch_v1 as filtered
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_theta6_lowering as lowering
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def pair(value):
    return old.gaussian(value)

def mul(x, y):
    return x[0]*y[0]-x[1]*y[1], x[0]*y[1]+x[1]*y[0]

def add(out, key, z, factor):
    if z != (0, 0):
        out[key][0] += factor*z[0]
        out[key][1] += factor*z[1]

def transport_rows(power, k, branch, copy, cache, bindings):
    key = k, branch, copy
    if key not in cache:
        choices = []
        for path in BASE.glob(f'coupled_transverse_third_s{power}_selected_k{k}_*.json'):
            item = json.loads(path.read_text())
            if branch in item['branches'] and copy in item['copies']:
                choices.append((path, item))
        assert len(choices) == 1, (key, len(choices))
        selected_path, selected = choices[0]
        candidates = [ROOT/name for name in selected['bindings']
                      if name.endswith('.json') and
                      (Path(name).name.startswith('theta8_transport_') or
                       Path(name).name.startswith('coupled_third_old_theta8_transport_'))]
        assert len(candidates) == 1, (key, candidates)
        receipt_path = candidates[0]
        receipt = json.loads(receipt_path.read_text())
        binary = ROOT/receipt['payload']
        assert sha(binary) == receipt['payload_sha256']
        payload_cache = cache.setdefault('__payloads__', {})
        if binary not in payload_cache:
            with gzip.open(binary, 'rt') as handle:
                payload_cache[binary] = json.load(handle)['rows']
        abstract = payload_cache[binary]
        index = receipt['copies'].index(copy)
        rows = [row[index] for row in abstract]
        if k != receipt['k']:
            assert k == 8-receipt['k']
            rows = [[[active, radical, value, denominator]
                     for radical, active, value, denominator in row]
                    for row in rows]
        cache[key] = rows
        bindings.update((selected_path, receipt_path, binary))
    return cache[key]

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('power', type=int, choices=(1, 2))
    parser.add_argument('--count', type=int, default=96)
    args = parser.parse_args()
    power = args.power
    solution_path = BASE/f'coupled_vector_320_transverse_third_s{power}_old_plus_vector9_k4scalar_selected_screen_v1.json'
    defect_path = BASE/f'coupled_vector_320_transverse_third_s{power}_defect_sparse_v1.json.gz'
    output = BASE/f'coupled_vector_320_transverse_third_s{power}_offsample_probe_v1.json'
    assert not output.exists()
    solution = json.loads(solution_path.read_text())
    assert solution['passed'] and solution['selected_cancellation']
    with gzip.open(defect_path, 'rt') as handle:
        defect_rows = json.load(handle)['rows']
    control = [tuple(row[:3]) for row in defect_rows[::max(1, len(defect_rows)//16)][:16]]
    off = []
    for a, alpha, mask, _, _ in defect_rows[::max(1, len(defect_rows)//args.count)]:
        key = (a, (alpha+1)%32, mask)
        if not sextic.selected(*key) and key not in off:
            off.append(key)
        if len(off) == args.count:
            break
    target = set(control+off)
    assert len(off) >= args.count//2 and len(target) == len(control)+len(off)
    targets_by_mask = defaultdict(set)
    for key in target:
        targets_by_mask[key[2]].add(key)
    allowed6 = {mask^(1<<rho) for _, _, mask in target
                for rho in range(32) if mask>>rho&1}
    allowed8 = {mask|(1<<beta) for _, _, mask in target
                for beta in range(32) if not(mask>>beta&1)}
    phase_path = ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual = [c@x@(-c) for x in gamma]
    old_actions = sextic.projected_actions(gamma, c, metric, dual)
    old_actions = {ext: [[(a, alpha, pair(value)) for a, alpha, value in row]
                         for row in beta]
                   for ext, beta in old_actions.items()}
    vector_actions = {}
    for leg in (0, 1):
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        raw[leg] = c.astype(complex)
        projected, _ = jet.project(raw, dual, metric)
        vector_actions[leg] = [[(a, alpha, pair(projected[a][alpha, beta]))
                                for a in range(11) for alpha in range(32)
                                if projected[a][alpha, beta]]
                               for beta in range(32)]
    momenta = {'v1': c@g[1], 'w1': c@g[6]}
    pactions = {name: [[(rho, pair(momentum[beta, rho]))
                        for rho in range(32) if momentum[beta, rho]]
                       for beta in range(32)]
                for name, momentum in momenta.items()}
    out = defaultdict(lambda: [Fraction(0), Fraction(0)])
    with gzip.open(lowering.PAYLOAD, 'rt') as handle:
        theta6 = json.load(handle)['modules']
    lower = json.loads(lowering.OUT.read_text())
    labels = json.loads(sextic.OUT.read_text())['source_channel_labels']
    sources = ([(BASE/'coupled_vector_320_theta2_second_selected_exact_v1.json', 'w1'),
                (BASE/'coupled_vector_320_transverse_mixed_second_exact_v1.json', 'v1')]
               if power == 1 else
               [(BASE/'coupled_vector_320_transverse_mixed_second_exact_v1.json', 'w1'),
                (BASE/'coupled_vector_320_transverse_pure_second_exact_v1.json', 'v1')])
    bindings = {solution_path, defect_path, phase_path, lowering.PAYLOAD,
                lowering.OUT, sextic.OUT, Path(__file__)}
    hits = Counter()
    for selected_path, momentum_label in sources:
        selected = json.loads(selected_path.read_text())
        assert selected['passed']
        bindings.add(selected_path)
        paction = pactions[momentum_label]
        for j, numerator, denominator in selected['nonzero_old_fourform_theta6_terms']:
            branch, degree, copy = labels[j]
            label = branch[:2] if branch.startswith('84') else branch
            index = lower['modules'][label]['copy_labels'].index([degree, copy])
            rows = [row[index] for row in theta6[label]]
            exts = list(itertools.combinations(range(9), lowering.transport.LENGTHS[label]))
            transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
            source = filtered.filtered_source(rows, exts, transformed, spinor, allowed6)
            assert 7260 % denominator == 0
            factor = numerator*(7260//denominator)
            for (ext, mask), value in source.items():
                source_pair = pair(value)
                for beta in range(32):
                    for rho, pvalue in paction[beta]:
                        if mask>>rho&1:
                            continue
                        newmask = mask|(1<<rho)
                        if newmask not in targets_by_mask:
                            continue
                        orientation = -1 if (mask & ((1<<rho)-1)).bit_count()&1 else 1
                        for a, alpha, action in old_actions[ext][beta]:
                            key = a, alpha, newmask
                            if key in target:
                                add(out, key, mul(mul(source_pair, pvalue), action),
                                    factor*orientation)
                                hits['defect'] += 1
        print('defect', momentum_label, 'hits', hits['defect'], flush=True)
    transport_cache = {}
    highest_path = BASE/'coupled_vector_320_theta8_highest_k4_scalar_v1.json'
    highest = json.loads(highest_path.read_text())
    bindings.add(highest_path)
    for term in solution['terms']:
        kind = term['label'][0]
        factor = Fraction(term['numerator'], term['denominator'])
        if kind == 'old':
            _, k, branch, copy = term['label']
            label = branch[:2] if branch.startswith('84') else branch
            rows = transport_rows(power, k, branch, copy, transport_cache, bindings)
            exts = list(itertools.combinations(range(9), lowering.transport.LENGTHS[label]))
            transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
            source = filtered.filtered_source(rows, exts, transformed, spinor, allowed8)
            actions = old_actions
        else:
            assert kind == 'scalar'
            _, k, copy, leg = term['label']
            assert k == 4
            rows = [[[radical, active, value, 1]
                     for radical, active, value in highest['basis'][copy]]]
            source = filtered.filtered_source(rows, [()], {(): {leg: 1}}, spinor, allowed8)
            actions = {leg: vector_actions[leg]}
        for (ext, mask), value in source.items():
            source_pair = pair(value)
            remaining = mask
            while remaining:
                bit = remaining & -remaining
                beta = bit.bit_length()-1
                remaining ^= bit
                newmask = mask^bit
                if newmask not in targets_by_mask:
                    continue
                orientation = -1 if (mask & (bit-1)).bit_count()&1 else 1
                for a, alpha, action in actions[ext][beta]:
                    key = a, alpha, newmask
                    if key in target:
                        add(out, key, mul(source_pair, action), factor*orientation)
                        hits['correction'] += 1
        print('correction', term['label'], 'source', len(source), flush=True)
    bad = [[*key, str(out[key][0]), str(out[key][1])]
           for key in sorted(target) if out[key][0] or out[key][1]]
    control_bad = [row for row in bad if tuple(row[:3]) in control]
    off_bad = [row for row in bad if tuple(row[:3]) in off]
    assert not control_bad, control_bad[:3]
    report = {'schema': f'coupled-vector-320-transverse-third-s{power}-offsample-probe-v1',
              'passed': True, 'selected_control_keys': len(control),
              'offsample_keys': len(off), 'offsample_nonzero': len(off_bad),
              'offsample_examples': off_bad[:16], 'action_hits': dict(hits),
              'bindings': {str(p.relative_to(ROOT)): sha(p) for p in sorted(bindings)},
              'boundary': 'Exact targeted off-sample check of a selected solution. A nonzero row disproves full-coordinate equality for this representative; zero rows do not prove it.'}
    output.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(output.relative_to(ROOT)), 'sha256': sha(output),
                      'offsample_nonzero': len(off_bad), 'examples': off_bad[:3]}), flush=True)

if __name__ == '__main__':
    main()
