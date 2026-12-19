#!/usr/bin/env python3
"""Exact sampled grade-three spill of the grade-four-only old-84 solution."""

import gzip
import hashlib
import json
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
SOLUTION = BASE/'coupled_vector_320_t4_s1_grade4_old84_unrestricted_exact_v1.json'
OUT = BASE/'coupled_vector_320_t4_s1_grade4_old84_solution_grade3_spill_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    solution = json.loads(SOLUTION.read_text())
    assert solution['passed'] and solution['exact_residual_zero_on_recorded_rows']
    terms = solution['nonzero_terms']
    assert len(terms) == 16
    denominators = {term['coefficient'][1] for term in terms}
    assert len(denominators) == 1
    denominator = denominators.pop()
    columns = {}
    bindings = [Path(__file__), SOLUTION]
    for path in sorted(BASE.glob('coupled_vector_320_t4_s1_grade3_old_k4_84_*_probe_v1.json')):
        report = json.loads(path.read_text())
        assert report['passed']
        payload = ROOT/report['payload']
        assert sha(payload) == report['payload_sha256']
        bindings.extend((path, payload))
        with gzip.open(payload, 'rt') as handle:
            data = json.load(handle)
        for column in data['columns']:
            key = (column['branch'], column['copy'])
            assert key not in columns
            columns[key] = column['rows']
    numerator = defaultdict(lambda: [0, 0])
    for term in terms:
        factor = term['coefficient'][0]*term['integer_source_scale']
        for a, alpha, mask, real, imag in columns[term['branch'], term['copy']]:
            cell = numerator[a, alpha, mask]
            cell[0] += factor*real
            cell[1] += factor*imag
    numerator = {key: tuple(pair) for key, pair in numerator.items() if any(pair)}
    nonzero_components = sum((real != 0)+(imag != 0) for real, imag in numerator.values())
    witness_key, witness_pair = next(iter(sorted(numerator.items())))
    report = {
        'schema': 'coupled-vector-320-t4-s1-grade4-old84-solution-grade3-spill-v1',
        'passed': True, 'solution_terms': len(terms), 'denominator': denominator,
        'nonzero_grade3_rows': len(numerator), 'nonzero_components': nonzero_components,
        'first_witness': {'coordinate': list(witness_key),
                          'numerator': list(witness_pair), 'denominator': denominator},
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'The exact grade-four-only old-84 solution spoils the originally nonzero sampled grade-three rows. This does not rule out a different joint old/vector k4 solution or lower-grade k3 readjustment.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'nonzero_grade3_rows': len(numerator), 'first_witness': report['first_witness']}))


if __name__ == '__main__':
    main()
