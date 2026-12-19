#!/usr/bin/env python3
"""Exact candidate for the joint selected grade-two/three old-parent equations."""

import gzip
import hashlib
import json
import math
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_theta2_first_lift_witness_v1 as exact
import direct_splitting_fourform330_d1_320_theta6_image as sextic

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
K3_GROUPS = ('36_0_15', '126_0_5', '126_5_10',
             '126_10_15', '126_15_20', '126_20_23')
K4_GROUPS = ((0, 3), (3, 8), (8, 12), (12, 16),
             (16, 20), (20, 24), (24, 28), (28, 32))
DEFECT = BASE/'coupled_vector_320_t4_s1_grade3_probe_residual_v1.json'
JOINT = BASE/'coupled_vector_320_t4_s1_grade23_k3_old84_joint_probe_v1.json'
OUT = BASE/'coupled_vector_320_t4_s1_grade23_joint_exact_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path, bindings):
    receipt = json.loads(path.read_text())
    assert receipt['passed']
    payload = ROOT/receipt['payload']
    assert sha(payload) == receipt['payload_sha256']
    bindings.extend((path, payload))
    with gzip.open(payload, 'rt') as handle:
        return json.load(handle)


def dictionary(rows):
    return {(a, alpha, mask): (re, im)
            for a, alpha, mask, re, im in rows}


def primitive(terms):
    scale = math.lcm(*(coefficient.denominator for coefficient in terms.values()))
    result = {j: int(coefficient*scale) for j, coefficient in terms.items()
              if coefficient}
    divisor = math.gcd(*result.values())
    return {j: coefficient//divisor for j, coefficient in result.items()}


def combine(columns, coefficients):
    out = defaultdict(lambda: [0, 0])
    for j, coefficient in coefficients.items():
        for key, pair in columns[j].items():
            slot = out[key]
            slot[0] += coefficient*pair[0]
            slot[1] += coefficient*pair[1]
    return {key: tuple(value) for key, value in out.items()
            if value[0] or value[1]}


def main():
    assert not OUT.exists()
    joint = json.loads(JOINT.read_text())
    assert joint['passed']
    assert all(item['residual_in_selected_span']
               for item in joint['ranks'].values())
    bindings = [JOINT, Path(__file__), Path(exact.__file__), Path(sextic.__file__)]
    grade2, grade3, k3_labels = [], [], []
    for stem in K3_GROUPS:
        pair = []
        for grade in (2, 3):
            path = BASE/f'coupled_vector_320_t4_s1_grade{grade}_old_k3_{stem}_probe_v1.json'
            pair.append(load(path, bindings)['columns'])
        assert [(item['branch'], item['copy']) for item in pair[0]] == [
            (item['branch'], item['copy']) for item in pair[1]]
        for lower, upper in zip(*pair):
            grade2.append(dictionary(lower['rows']))
            grade3.append(dictionary(upper['rows']))
            k3_labels.append((3, lower['branch'], lower['copy']))
    assert len(grade2) == len(grade3) == 38
    rank2, rows2, basis2 = sextic.rank_with_pivots(grade2, 65521)
    assert rank2 == len(basis2) == len(rows2) == 23
    matrix2 = [[grade2[j].get(key, (0, 0))[component] for j in basis2]
               for key, component in rows2]
    kernel = []
    kernel_images = []
    for dependent in range(38):
        if dependent in basis2:
            continue
        rhs = [grade2[dependent].get(key, (0, 0))[component]
               for key, component in rows2]
        coefficients = exact.solve(matrix2, rhs)
        direction_coefficients = {dependent: Fraction(1)}
        direction_coefficients.update({
            j: -coefficient for j, coefficient in zip(basis2, coefficients)
            if coefficient})
        direction = primitive(direction_coefficients)
        assert not combine(grade2, direction)
        kernel.append(direction)
        kernel_images.append(combine(grade3, direction))
        print('kernel', dependent, len(direction),
              len(kernel_images[-1]), flush=True)
    assert len(kernel) == len(kernel_images) == 15
    k4 = []
    k4_labels = []
    for start, stop in K4_GROUPS:
        path = BASE/f'coupled_vector_320_t4_s1_grade3_old_k4_84_{start}_{stop}_probe_v1.json'
        for item in load(path, bindings)['columns']:
            k4.append(dictionary(item['rows']))
            k4_labels.append((4, item['branch'], item['copy']))
    assert len(k4) == len(k4_labels) == 64
    columns = k4+kernel_images
    defect = dictionary(load(DEFECT, bindings)['rows'])
    assert len(defect) == 26792
    ranks = {}
    for prime in (65521, 65537):
        rank, pivots, independent = sextic.rank_with_pivots(columns, prime)
        augmented, _, _ = sextic.rank_with_pivots(columns+[defect], prime)
        assert (rank, augmented) == (50, 50)
        ranks[str(prime)] = {'old84_plus_k3_selected_kernel': rank,
                             'with_grade3_residual': augmented}
        if prime == 65521:
            rows3, basis3 = pivots, independent
    matrix3 = [[columns[j].get(key, (0, 0))[component] for j in basis3]
               for key, component in rows3]
    rhs = [-defect.get(key, (0, 0))[component]
           for key, component in rows3]
    solution = exact.solve(matrix3, rhs)
    scale = math.lcm(*(value.denominator for value in solution))
    weighted = {j: int(value*scale) for j, value in zip(basis3, solution)
                if value}
    residual = combine(columns, weighted)
    for key, pair in defect.items():
        old = residual.get(key, (0, 0))
        value = (old[0]+scale*pair[0], old[1]+scale*pair[1])
        if value == (0, 0):
            residual.pop(key, None)
        else:
            residual[key] = value
    assert not residual
    k3_coefficients = defaultdict(int)
    for j, coefficient in weighted.items():
        if j >= len(k4):
            for original, value in kernel[j-len(k4)].items():
                k3_coefficients[original] += coefficient*value
    assert not combine(grade2, k3_coefficients)
    report = {
        'schema': 'coupled-vector-320-t4-s1-grade23-joint-exact-v1',
        'passed': True,
        'integer_multiplier_of_grade3_residual': scale,
        'grade2_selected_kernel_dimension': len(kernel),
        'ranks': ranks,
        'old_k4_84_terms': [{'channel': k4_labels[j],
                             'coefficient': [coefficient, scale]}
                            for j, coefficient in sorted(weighted.items())
                            if j < len(k4) and coefficient],
        'old_k3_terms': [{'channel': k3_labels[j],
                          'coefficient': [coefficient, scale]}
                         for j, coefficient in sorted(k3_coefficients.items())
                         if coefficient],
        'exact_selected_grade2_residual_zero': True,
        'exact_selected_grade3_residual_zero': True,
        'selected_grade3_keys': len(defect),
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'Exact candidate only on nonzero grade-two and grade-three probe rows. Full grade-two/three target replay, zero-original-residual rows, source constraints, grade four and irreducibility remain open.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'k3_terms': len(report['old_k3_terms']),
                      'k4_terms': len(report['old_k4_84_terms']),
                      'scale': scale}), flush=True)


if __name__ == '__main__':
    main()
