#!/usr/bin/env python3
"""Batched exact old-parent theta-ten k4 transport for mixed fourth order."""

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
    parser.add_argument('label', choices=('36', '84', '126'))
    parser.add_argument('--start', type=int, required=True)
    parser.add_argument('--stop', type=int, required=True)
    args = parser.parse_args()
    highest_path = BASE/f'theta10_source_highest_fast_k4_{args.label}.json'
    highest = json.loads(highest_path.read_text())
    character = json.loads(CHAR.read_text())
    count = character['theta10_source_by_radical_degree']['4'][args.label]
    assert highest['passed'] and highest['radical_degree'] == 4
    assert highest['external_type'] == args.label
    assert highest['multiplicity'] == len(highest['basis']) == count
    assert 0 <= args.start < args.stop <= count
    stem = f'coupled_vector_320_t4_s1_old_transport_k4_{args.label}_{args.start}_{args.stop}_v1'
    out = BASE/f'{stem}.json'
    payload_path = BASE/f'{stem}.json.gz'
    assert not out.exists() and not payload_path.exists()
    columns = [{'radical_degree': 4, 'copy': i, 'seed': highest['basis'][i]}
               for i in range(args.start, args.stop)]
    summary, payload = lower.transport(args.label, columns)
    assert summary['dimension'] == int(args.label)
    assert summary['copies'] == len(columns)
    with payload_path.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s1-old-k4-transport-payload-v1',
                                 'radical_degree': 4,
                                 'external_type': args.label,
                                 'copies': list(range(args.start, args.stop)),
                                 'rows': payload}, separators=(',', ':')).encode())
    report = {'schema': 'coupled-vector-320-t4-s1-old-k4-transport-v1',
              'passed': True, 'radical_degree': 4,
              'external_type': args.label,
              'copies': list(range(args.start, args.stop)),
              'summary': summary,
              'payload': str(payload_path.relative_to(ROOT)),
              'payload_sha256': sha(payload_path),
              'bindings': {str(path.relative_to(ROOT)): sha(path)
                           for path in (highest_path, CHAR,
                                        Path(lower.__file__), Path(__file__))},
              'boundary': 'Exact abstract k4 transport only. Selected or full fourth-order image, vector channels and physical gates remain separate.'}
    out.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(out.relative_to(ROOT)), 'sha256': sha(out),
                      'label': args.label, 'copies': len(columns),
                      'payload_bytes': payload_path.stat().st_size}), flush=True)


if __name__ == '__main__':
    main()
