#!/usr/bin/env python3
"""Evaluate newly sealed k6 grade-five images on the two-grade dual."""

import gzip
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
DUAL = BASE / ('coupled_vector_320_t4_s2_fresh_grade5_k56_combined_369_84p17_84n13_'
               '1265_k53624_k51266_k5v1_screen_v1_joint_grade45_v1_exact_dual_v1.json')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    dual = json.loads(DUAL.read_text())
    assert dual['passed'] and dual['exact_exclusion']
    weights = {(row[0], row[1], row[2], row[3]): row[4]
               for row in dual['dual_rows'] if (row[2] & 0xffff).bit_count() == 5}
    assert len(weights) == 47
    bindings = {Path(__file__), DUAL}
    readings = []
    for branch in ('36', '84p', '84n', '126'):
        paths = sorted(BASE.glob(
            f'coupled_vector_320_t4_s2_fresh_grade5_old_k6_{branch}_*_v2.json'))
        for path in paths:
            receipt = json.loads(path.read_text())
            assert receipt['passed'] and receipt['branch'] == branch
            payload = ROOT / receipt['payload']
            assert sha(payload) == receipt['payload_sha256']
            bindings.update((path, payload))
            with gzip.open(payload, 'rt') as handle:
                columns = json.load(handle)['columns']
            for item in columns:
                reading = sum(weight * row[3 + part]
                              for row in item['rows']
                              for part in (0, 1)
                              if (weight := weights.get((*row[:3], part), 0)))
                readings.append({'label': f'old_k6_{branch}_copy{item["copy"]}',
                                 'reading': reading})
    assert len({item['label'] for item in readings}) == len(readings)
    signature = '_'.join(f'{branch}{sum(item["label"].startswith(f"old_k6_{branch}_") for item in readings)}'
                         for branch in ('36', '84p', '84n', '126'))
    out = BASE / f'coupled_vector_320_t4_s2_joint_dual_k6_response_{signature}_v1.json'
    assert not out.exists()
    report = {
        'schema': 'coupled-vector-320-t4-s2-joint-dual-k6-response-v1',
        'passed': True,
        'dual': str(DUAL.relative_to(ROOT)),
        'columns': len(readings),
        'nonzero_columns': sum(bool(item['reading']) for item in readings),
        'first_nonzero': [item for item in readings if item['reading']][:12],
        'readings': readings,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': ('Only the displayed old k6 images and the fixed two-grade '
                     'dual. A nonzero response defeats this dual, but does not '
                     'construct a simultaneous correction.'),
    }
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(out.relative_to(ROOT)), 'sha256': sha(out),
                      'columns': len(readings),
                      'nonzero_columns': report['nonzero_columns'],
                      'first_nonzero': report['first_nonzero'][:3]}), flush=True)


if __name__ == '__main__':
    main()
