#!/usr/bin/env python3
"""Exact old four-form theta-ten transport for the fixed-null fourth edge."""

import argparse
import gzip
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_lowering as lower

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
CHAR = BASE/'theta10_full_character_independent_audit.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('grade', type=int, choices=range(4))
    parser.add_argument('label', choices=('36', '84', '126'))
    parser.add_argument('--start', type=int, default=0)
    parser.add_argument('--stop', type=int)
    args = parser.parse_args()
    highest_path = BASE/(f'theta10_source_highest_fast_k2_{args.label}.json'
                         if args.grade == 2 else
                         f'theta10_source_highest_k{args.grade}_{args.label}.json')
    highest = json.loads(highest_path.read_text())
    character = json.loads(CHAR.read_text())
    count = character['theta10_source_by_radical_degree'][str(args.grade)][args.label]
    assert highest['passed'] and highest['radical_degree'] == args.grade
    assert highest['external_type'] == args.label
    assert highest['multiplicity'] == len(highest['basis']) == count
    assert count > 0
    stop = count if args.stop is None else args.stop
    assert 0 <= args.start < stop <= count
    stem = f'coupled_vector_320_t4_s0_old_transport_k{args.grade}_{args.label}_{args.start}_{stop}_v1'
    out = BASE/f'{stem}.json'
    payload_path = BASE/f'{stem}.json.gz'
    assert not out.exists() and not payload_path.exists()
    columns = [{'radical_degree': args.grade, 'copy': i, 'seed': highest['basis'][i]}
               for i in range(args.start, stop)]
    summary, payload = lower.transport(args.label, columns)
    assert summary['dimension'] == int(args.label)
    with payload_path.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s0-old-transport-payload-v1',
                                 'radical_degree': args.grade,
                                 'external_type': args.label,
                                 'copies': list(range(args.start, stop)),
                                 'rows': payload}, separators=(',', ':')).encode())
    report = {'schema': 'coupled-vector-320-t4-s0-old-transport-v1',
              'passed': True, 'radical_degree': args.grade,
              'external_type': args.label,
              'copies': list(range(args.start, stop)),
              'summary': summary,
              'payload': str(payload_path.relative_to(ROOT)),
              'payload_sha256': sha(payload_path),
              'bindings': {str(path.relative_to(ROOT)): sha(path)
                           for path in (highest_path, CHAR,
                                        Path(lower.__file__), Path(__file__))},
              'boundary': 'Exact abstract Spin9 lowering only. Physical projected image and fixed-null fourth-order lift remain separate.'}
    out.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(out.relative_to(ROOT)), 'sha256': sha(out),
                      'grade': args.grade, 'label': args.label,
                      'copies': len(columns), 'payload_bytes': payload_path.stat().st_size},
                     sort_keys=True), flush=True)


if __name__ == '__main__':
    main()
