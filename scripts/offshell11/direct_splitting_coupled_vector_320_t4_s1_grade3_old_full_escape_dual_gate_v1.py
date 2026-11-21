#!/usr/bin/env python3
"""Audit the second grade-three dual against every old-parent k4 channel."""

import gzip
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
DUAL = BASE/'coupled_vector_320_t4_s1_grade3_old84_escape_dual_v1.json'
CHAR = BASE/'theta10_full_character_independent_audit.json'
OUT = BASE/'coupled_vector_320_t4_s1_grade3_old_full_escape_dual_gate_v1.json'
ZERO_IMAGE = {
    '36': ((0, 3), (3, 8), (8, 12), (12, 16)),
    '126': ((0, 3), (3, 7), (7, 10)),
}
DUAL_RESPONSES = {
    '36': ((16, 20), (20, 24)),
    '126': ((10, 14), (14, 18), (18, 20), (20, 22),
            (22, 24), (24, 26), (26, 28), (28, 30)),
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_bindings(receipt):
    for relative, digest in receipt['bindings'].items():
        assert sha(ROOT/relative) == digest, relative


def main():
    assert not OUT.exists()
    dual = json.loads(DUAL.read_text())
    character = json.loads(CHAR.read_text())
    assert dual['passed'] and dual['exact_zero_old84_responses'] == 64
    assert dual['exact_zero_k3_escape_response']
    assert dual['exact_original_residual_response'] != 0
    verify_bindings(dual)
    counts = character['theta10_source_by_radical_degree']['4']
    assert counts == {'36': 24, '84': 32, '126': 30,
                      'physical_total': 118}
    paths = [Path(__file__), DUAL, CHAR]
    tested = {'36': set(), '84p': set(range(32)),
              '84n': set(range(32)), '126': set()}
    evidence = []
    for label, groups in ZERO_IMAGE.items():
        for start, stop in groups:
            path = BASE/f'coupled_vector_320_t4_s1_grade3_old_k4_{label}_{start}_{stop}_probe_v1.json'
            receipt = json.loads(path.read_text())
            assert receipt['passed'] and receipt['copies'] == list(range(start, stop))
            verify_bindings(receipt)
            payload = ROOT/receipt['payload']
            assert sha(payload) == receipt['payload_sha256']
            with gzip.open(payload, 'rt') as handle:
                columns = json.load(handle)['columns']
            assert len(columns) == stop-start
            assert all(not item['rows'] and item['branch'] == label and
                       item['copy'] in range(start, stop) for item in columns)
            tested[label].update(range(start, stop))
            paths.extend((path, payload))
            evidence.append({'label': label, 'copies': [start, stop],
                             'method': 'full image zero on all nonzero residual probe rows'})
    for label, groups in DUAL_RESPONSES.items():
        for start, stop in groups:
            path = BASE/f'coupled_vector_320_t4_s1_grade3_old_k4_{label}_{start}_{stop}_escape_dual_v1.json'
            receipt = json.loads(path.read_text())
            assert receipt['passed'] and receipt['copies'] == list(range(start, stop))
            verify_bindings(receipt)
            assert receipt['all_dual_responses_zero']
            assert all(item['branch'] == label and item['copy'] in range(start, stop)
                       and item['response'] == 0 for item in receipt['responses'])
            assert len(receipt['responses']) == stop-start
            tested[label].update(range(start, stop))
            paths.append(path)
            evidence.append({'label': label, 'copies': [start, stop],
                             'method': 'exact sparse-dual response zero'})
    assert tested == {'36': set(range(24)), '84p': set(range(32)),
                      '84n': set(range(32)), '126': set(range(30))}
    report = {
        'schema': 'coupled-vector-320-t4-s1-grade3-old-full-escape-dual-gate-v1',
        'passed': True,
        'fixed_representative_old_k4_plus_one_k3_escape_obstructed': True,
        'old_channels': 118,
        'counts': {key: len(value) for key, value in tested.items()},
        'dual_support': len(dual['dual_terms']),
        'exact_residual_response': dual['exact_original_residual_response'],
        'exact_k3_escape_response_zero': True,
        'exact_source_responses_zero': 118,
        'evidence': evidence,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in paths},
        'boundary': 'This excludes old k4 repair even after the one recorded full-grade-two-null k3 escape direction. Other full-grade-two-null k3 directions, k2 ambiguity, vector k4, grade four, other fourth coefficients, source constraints and irreducibility remain open.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'channels': report['old_channels'],
                      'response': report['exact_residual_response']}), flush=True)


if __name__ == '__main__':
    main()
