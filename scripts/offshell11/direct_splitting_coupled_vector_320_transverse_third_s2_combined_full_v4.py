#!/usr/bin/env python3
"""Full-coordinate integer replay of one mixed third-order radical grade."""
import argparse
import gzip
import hashlib
import itertools
import json
import math
import sys
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_transverse_third_offsample_probe_v1 as probe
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

def add_source(out, key, value, factor):
    re, im = old.gaussian(value)
    x, y = out.get(key, (0, 0))
    x += factor*re
    y += factor*im
    if x or y:
        out[key] = (x, y)
    else:
        out.pop(key, None)

def add_target(out, key, value):
    x, y = out.get(key, (0, 0))
    x += value[0]
    y += value[1]
    if x or y:
        out[key] = (x, y)
    else:
        out.pop(key, None)

class GradeAllow:
    def __init__(self, grades):
        self.grades = frozenset(grades)

    def __contains__(self, mask):
        return (mask&65535).bit_count() in self.grades

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('power', type=int, choices=(1, 2))
    parser.add_argument('grade', type=int, choices=range(8))
    parser.add_argument('--capture-spill', action='store_true')
    parser.add_argument('--s1-grade45-delta', action='store_true')
    parser.add_argument('--s2-grade23-delta', action='store_true')
    parser.add_argument('--s2-second-delta', action='store_true')
    args = parser.parse_args()
    power, grade = args.power, args.grade
    assert grade in (range(0, 6) if power == 1 else range(2, 7))
    assert not args.s1_grade45_delta or (power == 1 and grade == 4)
    assert not args.s2_grade23_delta or (power == 2 and grade == 3)
    assert not args.s2_second_delta or (power == 2 and grade == 3 and
                                        args.s2_grade23_delta)
    assert not (args.s1_grade45_delta and args.s2_grade23_delta)
    solution_path = BASE/f'coupled_vector_320_transverse_third_s{power}_old_plus_vector9_k4scalar_selected_screen_v1.json'
    stem = f'coupled_vector_320_transverse_third_s{power}_full_grade{grade}'
    suffix = ('_with_two_deltas_spill_v4.json' if args.s2_second_delta and args.capture_spill else
              '_with_two_deltas_v4.json' if args.s2_second_delta else
              '_with_delta_v2.json' if (args.s1_grade45_delta or args.s2_grade23_delta) else
              '_spill_v2.json' if args.capture_spill else '_v1.json')
    output = BASE/(stem+suffix)
    assert not output.exists()
    solution = json.loads(solution_path.read_text())
    assert solution['passed'] and solution['selected_cancellation']
    original_scale = math.lcm(*(term['denominator'] for term in solution['terms']))
    delta = None
    delta_scale = 1
    if args.s1_grade45_delta or args.s2_grade23_delta:
        delta_path = BASE/('coupled_vector_320_transverse_third_s1_grade45_joint_delta_v1.json'
                           if args.s1_grade45_delta else
                           'coupled_vector_320_transverse_third_s2_grade23_joint_delta_v1.json')
        delta = json.loads(delta_path.read_text())
        assert delta['passed'] and delta['exact_sample_passed']
        delta_scale = math.lcm(*(term[-1] for term in delta['exact_terms']))
    second_delta = None
    if args.s2_second_delta:
        second_path = BASE/'coupled_vector_320_transverse_third_s2_grade123_joint_old_screen_v1.json'
        second_delta = json.loads(second_path.read_text())
        assert second_delta['passed'] and second_delta['exact_sample_passed']
        assert all(term[-1] == 1 for term in second_delta['exact_terms'])
    scale = original_scale*delta_scale
    phase_path = ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual = [c@x@(-c) for x in gamma]
    old_actions = sextic.projected_actions(gamma, c, metric, dual)
    old_actions = {ext: [[(a, alpha, old.gaussian(value))
                         for a, alpha, value in row] for row in beta]
                   for ext, beta in old_actions.items()}
    vector_actions = {}
    for leg in (0, 1):
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        raw[leg] = c.astype(complex)
        projected, _ = jet.project(raw, dual, metric)
        vector_actions[leg] = [[(a, alpha, old.gaussian(projected[a][alpha, beta]))
                                for a in range(11) for alpha in range(32)
                                if projected[a][alpha, beta]] for beta in range(32)]
    momenta = {'v1': c@g[1], 'w1': c@g[6]}
    pactions = {name: [[(rho, old.gaussian(momentum[beta, rho]))
                        for rho in range(32) if momentum[beta, rho]]
                       for beta in range(32)] for name, momentum in momenta.items()}
    with gzip.open(lowering.PAYLOAD, 'rt') as handle:
        theta6 = json.load(handle)['modules']
    lower = json.loads(lowering.OUT.read_text())
    labels = json.loads(sextic.OUT.read_text())['source_channel_labels']
    sources = ([(BASE/'coupled_vector_320_theta2_second_selected_exact_v1.json', 'w1'),
                (BASE/'coupled_vector_320_transverse_mixed_second_exact_v1.json', 'v1')]
               if power == 1 else
               [(BASE/'coupled_vector_320_transverse_mixed_second_exact_v1.json', 'w1'),
                (BASE/'coupled_vector_320_transverse_pure_second_exact_v1.json', 'v1')])
    defect_sources = {name: {} for _, name in sources}
    allowed6 = GradeAllow((grade-1, grade))
    allowed8 = GradeAllow((grade, grade+1))
    bindings = {solution_path, phase_path, lowering.PAYLOAD, lowering.OUT,
                sextic.OUT, Path(__file__), Path(probe.__file__)}
    if delta is not None:
        bindings.add(delta_path)
    if second_delta is not None:
        bindings.add(second_path)
    source_counts = Counter()
    for selected_path, momentum_label in sources:
        selected = json.loads(selected_path.read_text())
        assert selected['passed']
        bindings.add(selected_path)
        combined = defect_sources[momentum_label]
        for j, numerator, denominator in selected['nonzero_old_fourform_theta6_terms']:
            branch, degree, copy = labels[j]
            if degree not in (grade-1, grade):
                continue
            label = branch[:2] if branch.startswith('84') else branch
            index = lower['modules'][label]['copy_labels'].index([degree, copy])
            rows = [row[index] for row in theta6[label]]
            exts = list(itertools.combinations(range(9), lowering.transport.LENGTHS[label]))
            transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
            source = filtered.filtered_source(rows, exts, transformed, spinor, allowed6)
            assert 7260 % denominator == 0
            factor = scale*numerator*(7260//denominator)
            for key, value in source.items():
                add_source(combined, key, value, factor)
            source_counts['defect_input'] += len(source)
            del source
        print('defect combined', momentum_label, len(combined), flush=True)
    correction = {}
    transport_cache = {}
    highest_path = BASE/'coupled_vector_320_theta8_highest_k4_scalar_v1.json'
    highest = json.loads(highest_path.read_text())
    bindings.add(highest_path)
    for step, term in enumerate(solution['terms'], 1):
        kind = term['label'][0]
        factor = term['numerator']*(scale//term['denominator'])
        if kind == 'old':
            _, k, branch, copy = term['label']
            if k not in (grade, grade+1):
                continue
            label = branch[:2] if branch.startswith('84') else branch
            rows = probe.transport_rows(power, k, branch, copy, transport_cache, bindings)
            exts = list(itertools.combinations(range(9), lowering.transport.LENGTHS[label]))
            transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
            source = filtered.filtered_source(rows, exts, transformed, spinor, allowed8)
        else:
            assert kind == 'scalar'
            _, k, copy, leg = term['label']
            assert k == 4
            if k not in (grade, grade+1):
                continue
            rows = [[[radical, active, value, 1]
                     for radical, active, value in highest['basis'][copy]]]
            source = filtered.filtered_source(rows, [()], {(): {leg: 1}}, spinor, allowed8)
        for key, value in source.items():
            add_source(correction, key, value, factor)
        source_counts['correction_input'] += len(source)
        del source
        print('correction', step, 'combined', len(correction), flush=True)
    if delta is not None:
        for step, (k, branch, copy, numerator, denominator) in enumerate(delta['exact_terms'], 1):
            assert k in ((5,) if power == 1 else (2, 3)) and delta_scale % denominator == 0
            if k not in (grade, grade+1):
                continue
            label = branch[:2] if branch.startswith('84') else branch
            rows = probe.transport_rows(power, k, branch, copy, transport_cache, bindings)
            exts = list(itertools.combinations(range(9), lowering.transport.LENGTHS[label]))
            transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
            source = filtered.filtered_source(rows, exts, transformed, spinor, allowed8)
            factor = numerator*(delta_scale//denominator)
            for key, value in source.items():
                add_source(correction, key, value, factor)
            source_counts['delta_input'] += len(source)
            del source
            print('delta', step, 'combined', len(correction), flush=True)
    if second_delta is not None:
        for step, (k, branch, copy, numerator, denominator) in enumerate(second_delta['exact_terms'], 1):
            assert k in (2, 3) and denominator == 1
            if k not in (grade, grade+1):
                continue
            label = branch[:2] if branch.startswith('84') else branch
            rows = probe.transport_rows(power, k, branch, copy, transport_cache, bindings)
            exts = list(itertools.combinations(range(9), lowering.transport.LENGTHS[label]))
            transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
            source = filtered.filtered_source(rows, exts, transformed, spinor, allowed8)
            for key, value in source.items():
                add_source(correction, key, value, numerator)
            source_counts['second_delta_input'] += len(source)
            del source
            print('second_delta', step, 'combined', len(correction), flush=True)
    residual = {}
    records = Counter()
    defect_source_support = {name: len(source) for name, source in defect_sources.items()}
    for momentum_label, combined in defect_sources.items():
        paction = pactions[momentum_label]
        for (ext, mask), value in combined.items():
            for beta in range(32):
                for rho, pvalue in paction[beta]:
                    if mask>>rho&1:
                        continue
                    orientation = -1 if (mask&((1<<rho)-1)).bit_count()&1 else 1
                    target = mask|(1<<rho)
                    if (target&65535).bit_count() != grade:
                        continue
                    term = probe.mul(value, pvalue)
                    for a, alpha, action in old_actions[ext][beta]:
                        z = probe.mul(term, action)
                        add_target(residual, (a, alpha, target),
                                   (orientation*z[0], orientation*z[1]))
                        records['defect'] += 1
        print('defect forward', momentum_label, 'residual', len(residual), flush=True)
        combined.clear()
    for (ext, mask), value in correction.items():
        remaining = mask
        while remaining:
            bit = remaining & -remaining
            beta = bit.bit_length()-1
            remaining ^= bit
            target = mask^bit
            if (target&65535).bit_count() != grade:
                continue
            orientation = -1 if (mask&(bit-1)).bit_count()&1 else 1
            actions = vector_actions[ext] if isinstance(ext, int) else old_actions[ext]
            for a, alpha, action in actions[beta]:
                z = probe.mul(value, action)
                add_target(residual, (a, alpha, target),
                           (orientation*z[0], orientation*z[1]))
                records['correction'] += 1
    nonzero_by_grade = Counter((mask&65535).bit_count() for _, _, mask in residual)
    assert set(nonzero_by_grade) <= {grade}
    examples = [[a, alpha, mask, re, im]
                for (a, alpha, mask), (re, im) in sorted(residual.items())[:12]]
    report = {'schema': f'coupled-vector-320-transverse-third-s{power}-full-grade{grade}-v1',
              'passed': not residual, 'power': power, 'radical_grade': grade,
              'integer_scale_relative_to_selected_defect': scale,
              'additional_delta_terms': len(delta['exact_terms']) if delta is not None else 0,
              'second_delta_terms': len(second_delta['exact_terms']) if second_delta is not None else 0,
              'additional_delta_scale': delta_scale,
              'defect_source_support': defect_source_support,
              'correction_source_support': len(correction),
              'source_input_records': dict(source_counts),
              'forward_action_records': dict(records),
              'nonzero_full_residual_keys': len(residual),
              'mismatch_examples': examples,
              'arithmetic': 'Gaussian integer source conversion followed by Python arbitrary-precision integer pair accumulation',
              'bindings': {str(p.relative_to(ROOT)): sha(p) for p in sorted(bindings)},
              'boundary': 'Full-coordinate check of one radical grade only. Other grades, source constraints, physical quotient and supersymmetry closure remain separate.'}
    if args.capture_spill:
        payload_path = BASE/(stem+('_with_two_deltas_spill_v4.json.gz'
                                  if args.s2_second_delta else '_spill_v2.json.gz'))
        assert not payload_path.exists()
        with payload_path.open('wb') as raw:
            with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                               mtime=0, compresslevel=6) as compressed:
                compressed.write((json.dumps({'schema': report['schema']+'-spill-payload',
                                              'integer_scale': scale},
                                             separators=(',', ':'))[:-1]+',"rows":[').encode())
                for j, ((a, alpha, mask), (re, im)) in enumerate(sorted(residual.items())):
                    if j:
                        compressed.write(b',')
                    compressed.write(json.dumps([a, alpha, mask, re, im],
                                                separators=(',', ':')).encode())
                compressed.write(b']}')
        report['spill_payload'] = str(payload_path.relative_to(ROOT))
        report['spill_payload_sha256'] = sha(payload_path)
    output.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(output.relative_to(ROOT)), 'sha256': sha(output),
                      'passed': report['passed'], 'nonzero': len(residual),
                      'records': dict(records)}), flush=True)

if __name__ == '__main__':
    main()
