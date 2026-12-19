#!/usr/bin/env python3
"""Exact rational residual-row solution without preserving the grade-three equation."""

import gzip
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_theta2_first_lift_witness_v1 as exact
import direct_splitting_fourform330_d1_320_theta6_image as sextic

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
DEFECT = BASE/'coupled_vector_320_t4_s1_grade4_joint_selected_reduce_v1.json'
OUT = BASE/'coupled_vector_320_t4_s1_grade4_old84_unrestricted_exact_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path, bindings):
    report = json.loads(path.read_text())
    assert report['passed']
    payload = ROOT/report['payload']
    assert sha(payload) == report['payload_sha256']
    bindings.extend((path, payload))
    with gzip.open(payload, 'rt') as handle:
        return report, json.load(handle)


def main():
    assert not OUT.exists()
    bindings = [Path(__file__), Path(exact.__file__), Path(sextic.__file__)]
    _, data = load(DEFECT, bindings)
    residual = {tuple(row[:3]): tuple(row[3:]) for row in data['rows']}
    assert len(residual) == 44529
    columns, labels, scales = [], [], []
    for branch in ('84p', '84n'):
        for copy in range(32):
            path = BASE/f'coupled_vector_320_t4_s1_k4_old_{branch}_copy{copy}_targeted4_v1.json'
            report, data = load(path, bindings)
            assert report['branch'] == branch and report['copy'] == copy
            columns.append({tuple(row[:3]): tuple(row[3:]) for row in data['rows']})
            labels.append(f'{branch}_copy{copy}')
            scales.append(report['integer_source_scale'])
    ranks = {}
    for prime in (65521, 65537):
        rank, pivots, independent = sextic.rank_with_pivots(columns, prime)
        augmented, _, _ = sextic.rank_with_pivots(columns+[residual], prime)
        ranks[str(prime)] = {'image_rank': rank, 'with_residual': augmented}
        assert (rank, augmented) == (32, 32)
        if prime == 65521:
            chosen_rows, chosen_columns = pivots, independent
    matrix = [[columns[j].get(key, (0, 0))[component]
               for j in chosen_columns]
              for key, component in chosen_rows]
    rhs = [-residual.get(key, (0, 0))[component]
           for key, component in chosen_rows]
    coefficients = exact.solve(matrix, rhs)
    nonzero = []
    for key in residual:
        for component in (0, 1):
            value = Fraction(residual[key][component])
            value += sum(coefficient*columns[j].get(key, (0, 0))[component]
                         for j, coefficient in zip(chosen_columns, coefficients)
                         if coefficient)
            if value:
                nonzero.append([*key, component, str(value)])
                if len(nonzero) >= 5:
                    break
        if nonzero:
            break
    assert not nonzero, nonzero
    terms = [{'branch': labels[j].split('_')[0], 'copy': int(labels[j].split('copy')[1]),
              'integer_source_scale': scales[j],
              'coefficient': [coefficient.numerator, coefficient.denominator]}
             for j, coefficient in zip(chosen_columns, coefficients) if coefficient]
    report = {
        'schema': 'coupled-vector-320-t4-s1-grade4-old84-unrestricted-exact-v1',
        'passed': True, 'residual_rows': len(residual), 'source_columns': 64,
        'ranks': ranks, 'minor_rows': [[*key, component] for key, component in chosen_rows],
        'chosen_columns': [labels[j] for j in chosen_columns],
        'nonzero_terms': terms, 'exact_residual_zero_on_recorded_rows': True,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'Exact rational cancellation only on the 44,529 originally nonzero selected grade-four rows. The old k4 coefficients are unrestricted and generally spoil the already-closed grade-three equation. Initially zero selected grade-four rows, full grade four, and all other fourth-order gates remain open.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'nonzero_terms': len(terms), 'rows': len(residual)}), flush=True)


if __name__ == '__main__':
    main()
