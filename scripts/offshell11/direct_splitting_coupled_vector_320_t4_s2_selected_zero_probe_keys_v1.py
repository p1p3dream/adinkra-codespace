#!/usr/bin/env python3
"""Choose selected target keys absent from the recorded defect support."""

import gzip
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta6_image as sextic

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
DEFECT = BASE / 'coupled_vector_320_t4_s2_selected_defect_v1.json'
OUT = BASE / 'coupled_vector_320_t4_s2_selected_zero_probe_keys_v1.json'
PER_GRADE = 2048


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def splitmix64(value):
    mask = (1 << 64) - 1
    x = (value + 0x9e3779b97f4a7c15) & mask
    x = ((x ^ (x >> 30)) * 0xbf58476d1ce4e5b9) & mask
    x = ((x ^ (x >> 27)) * 0x94d049bb133111eb) & mask
    return x ^ (x >> 31)


def main():
    assert not OUT.exists()
    receipt = json.loads(DEFECT.read_text())
    assert receipt['passed'] and receipt['selected_nonzero_target_keys'] == 1001231
    payload = ROOT / receipt['payload']
    assert sha(payload) == receipt['payload_sha256']
    with gzip.open(payload, 'rt') as handle:
        rows = json.load(handle)['rows']
    support = {tuple(row[:3]) for row in rows}
    assert len(support) == 1001231
    chosen = {}
    for grade in (4, 5):
        masks = {row[2] for row in rows
                 if (row[2] & 0xffff).bit_count() == grade}
        ordered = sorted(masks, key=lambda mask: (splitmix64(mask), mask))
        keys = []
        for mask in ordered:
            for a in range(11):
                for alpha in range(32):
                    key = (a, alpha, mask)
                    if sextic.selected(*key) and key not in support:
                        keys.append(key)
                        break
                else:
                    continue
                break
            if len(keys) == PER_GRADE:
                break
        assert len(keys) == len(set(keys)) == PER_GRADE
        assert len({key[2] for key in keys}) == PER_GRADE
        chosen[str(grade)] = [list(key) for key in sorted(keys)]
    report = {
        'schema': 'coupled-vector-320-t4-s2-selected-zero-probe-keys-v1',
        'passed': True,
        'keys_per_grade': PER_GRADE,
        'selected_keys_by_grade': chosen,
        'bindings': {str(path.relative_to(ROOT)): sha(path)
                     for path in (Path(__file__), DEFECT, payload,
                                  Path(sextic.__file__))},
        'boundary': ('These 4,096 target coordinates satisfy the same selected '
                     'projection rule but are absent from the nonzero selected '
                     'defect support. Zero in the initial defect is established '
                     'only for the recorded selected replay. They remain a '
                     'targeted off-support test, not a full zero-row inventory.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'counts': {g: len(v)
                                                  for g, v in chosen.items()}}), flush=True)


if __name__ == '__main__':
    main()
