#!/usr/bin/env python3
"""Compare exact selected defect supports at the second and third s powers."""

import gzip
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
S2 = BASE / 'coupled_vector_320_t4_s2_selected_defect_v1.json'
S3 = BASE / 'coupled_vector_320_t4_s3_selected_defect_v1.json'
OUT = BASE / 'coupled_vector_320_t4_s23_selected_support_relation_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rows(receipt):
    payload = ROOT / receipt['payload']
    assert sha(payload) == receipt['payload_sha256']
    with gzip.open(payload, 'rt') as handle:
        records = json.load(handle)['rows']
    return payload, {
        grade: {tuple(row[:3]): tuple(row[3:]) for row in records
                if (row[2] & 0xffff).bit_count() == grade}
        for grade in (3, 4, 5)
    }


def different_complex_ratio(x1, y1, x2, y2):
    ar, ai = x1
    br, bi = y1
    cr, ci = x2
    dr, di = y2
    return (ar * dr - ai * di - br * cr + bi * ci != 0 or
            ar * di + ai * dr - br * ci - bi * cr != 0)


def main():
    assert not OUT.exists()
    s2 = json.loads(S2.read_text())
    s3 = json.loads(S3.read_text())
    assert s2['passed'] and s3['passed']
    p2, d2 = rows(s2)
    p3, d3 = rows(s3)
    grades = {}
    for grade in (3, 4, 5):
        a, b = d2[grade], d3[grade]
        both = a.keys() & b.keys()
        first = min(both)
        witness = None
        for key in sorted(both):
            if different_complex_ratio(a[first], b[first], a[key], b[key]):
                witness = {'first_key': first, 'first_s2': a[first],
                           'first_s3': b[first], 'second_key': key,
                           'second_s2': a[key], 'second_s3': b[key]}
                break
        grades[str(grade)] = {
            's2_nonzero_keys': len(a), 's3_nonzero_keys': len(b),
            'intersection_keys': len(both),
            's2_only_keys': len(a) - len(both),
            's3_only_keys': len(b) - len(both),
            'not_single_complex_rescaling_witness': witness,
        }
    assert grades['3']['s3_only_keys'] == 0
    assert grades['4']['s2_only_keys'] == grades['4']['s3_only_keys'] == 0
    assert grades['5']['s3_only_keys'] == 0
    assert grades['5']['s2_only_keys'] == 76
    assert grades['4']['not_single_complex_rescaling_witness'] is not None
    report = {
        'schema': 'coupled-vector-320-t4-s23-selected-support-relation-v1',
        'passed': True, 'grades': grades,
        'bindings': {str(p.relative_to(ROOT)): sha(p)
                     for p in (S2, S3, p2, p3, Path(__file__))},
        'boundary': ('Exact support and scalar-ratio comparison of two saved '
                     '1/32 hash-selected defects only. Nested support is not '
                     'a correction, a full-target relation, or an '
                     'irreducibility result.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'grades': {
                          grade: {key: value for key, value in data.items()
                                  if key != 'not_single_complex_rescaling_witness'}
                          for grade, data in grades.items()}}))


if __name__ == '__main__':
    main()
