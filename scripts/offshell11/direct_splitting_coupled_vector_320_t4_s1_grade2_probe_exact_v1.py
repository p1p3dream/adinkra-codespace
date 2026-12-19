#!/usr/bin/env python3
"""Exact 1/256 grade-two candidate from the first 25 old k3 channels."""

import gzip
import hashlib
import json
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_theta2_first_lift_witness_v1 as exact
import direct_splitting_coupled_vector_320_t4_s1_grade2_old_k3_probe_v1 as probe
import direct_splitting_fourform330_d1_320_theta6_image as sextic

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
DEFECT = BASE/'coupled_vector_320_t4_s1_grade2_full_v1.json'
IMAGES = [BASE/f'coupled_vector_320_t4_s1_grade2_old_k3_{stem}_probe_v1.json'
          for stem in ('36_0_15', '126_0_5', '126_5_10')]
OUT = BASE/'coupled_vector_320_t4_s1_grade2_probe_exact_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path):
    receipt = json.loads(path.read_text())
    assert receipt['passed']
    payload = ROOT/receipt['payload']
    assert sha(payload) == receipt['payload_sha256']
    with gzip.open(payload, 'rt') as handle:
        data = json.load(handle)
    return receipt, payload, data


def entries(column):
    return {(key, component): value
            for key, pair in column.items()
            for component, value in enumerate(pair) if value}


def main():
    assert not OUT.exists()
    _, defect_payload, defect_data = load(DEFECT)
    defect = {(a, alpha, mask): (re, im)
              for a, alpha, mask, re, im in defect_data['rows']
              if probe.probe_selected(a, alpha, mask)}
    assert len(defect) == 9105
    labels = []
    columns = []
    bindings = [DEFECT, defect_payload, Path(probe.__file__), Path(__file__)]
    for path in IMAGES:
        _, payload, data = load(path)
        for item in data['columns']:
            labels.append((item['k'], item['branch'], item['copy']))
            columns.append({(a, alpha, mask): (re, im)
                            for a, alpha, mask, re, im in item['rows']})
        bindings.extend((path, payload))
    assert len(columns) == 25
    ranks = {}
    for prime in (65521, 65537):
        rank, pivots, independent = sextic.rank_with_pivots(columns, prime)
        augmented, _, _ = sextic.rank_with_pivots(columns+[defect], prime)
        ranks[str(prime)] = {'old_subset_image': rank, 'with_defect': augmented}
        if prime == 65521:
            exact_pivots, exact_independent = pivots, independent
    assert ranks['65521'] == ranks['65537'] == {'old_subset_image': 23,
                                                'with_defect': 23}
    matrix = [[columns[j].get(key, (0, 0))[component]
               for j in exact_independent]
              for key, component in exact_pivots]
    rhs = [defect.get(key, (0, 0))[component]
           for key, component in exact_pivots]
    coefficients = exact.solve(matrix, rhs)
    result = defaultdict(Fraction)
    for j, coefficient in zip(exact_independent, coefficients):
        if not coefficient:
            continue
        for key, value in entries(columns[j]).items():
            result[key] += coefficient*value
    assert {key: value for key, value in result.items() if value} == entries(defect)
    terms = [{'channel': list(labels[j]),
              'coefficient': [value.numerator, value.denominator]}
             for j, value in zip(exact_independent, coefficients) if value]
    report = {'schema': 'coupled-vector-320-t4-s1-grade2-probe-exact-v1',
              'passed': True, 'probe_modulus': 256,
              'selected_grade2_keys': len(defect),
              'old_subset_columns': len(columns), 'ranks': ranks,
              'solution_terms': terms, 'exact_probe_residual_nonzero': 0,
              'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
              'boundary': 'Exact candidate on a 1/256 subset of nonzero full grade-two residual keys. Full-coordinate replay, zero-defect rows, grade-three spill and other fourth coefficients remain open.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'rank': 23, 'terms': terms}), flush=True)


if __name__ == '__main__':
    main()
