#!/usr/bin/env python3
"""Transport theta-eight channels omitted by the prior residual-support screen."""
import argparse
import gzip
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_lowering as transport

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('k', type=int, choices=(2, 3, 4, 5, 6))
    parser.add_argument('label', choices=('36', '84', '126'))
    parser.add_argument('--start', type=int, required=True)
    parser.add_argument('--count', type=int, default=2)
    args = parser.parse_args()
    source = BASE / f'theta8_highest_k{args.k}_{args.label}.json'
    data = json.loads(source.read_text())
    if not data['passed']:
        raise AssertionError('unpassed highest basis')
    end = min(args.start + args.count, len(data['basis']))
    if not 0 <= args.start < end:
        raise AssertionError('empty batch')
    columns = [{'radical_degree': args.k, 'copy': j,
                'seed': data['basis'][j]}
               for j in range(args.start, end)]
    summary, payload = transport.transport(args.label, columns)
    stem = f'theta8_leading_transport_k{args.k}_{args.label}_{args.start}_{end}'
    binary = BASE / f'{stem}.json.gz'
    receipt = BASE / f'{stem}.json'
    encoded = json.dumps({
        'schema': 'direct-splitting-fourform330-320-theta8-leading-transport-payload-v1',
        'k': args.k, 'label': args.label, 'copies': list(range(args.start, end)),
        'rows': payload,
    }, separators=(',', ':')).encode()
    with binary.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0,
                           compresslevel=6) as zipped:
            zipped.write(encoded)
    report = {
        'schema': 'direct-splitting-fourform330-320-theta8-leading-transport-v1',
        'passed': True,
        'k': args.k, 'label': args.label,
        'copies': list(range(args.start, end)),
        'summary': summary,
        'highest_sha256': sha(source),
        'payload': str(binary.relative_to(ROOT)),
        'payload_sha256': sha(binary),
        'boundary': 'Exact Chevalley transport for theta-eight leading-symbol work. '
                    'Unlike the prior theta-seven residual-support pass, no '
                    'channel is skipped. Physical inverse invariant, P320 '
                    'image, and L330 scalar evaluation remain separate.',
    }
    receipt.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(receipt.relative_to(ROOT)),
                      'sha256': sha(receipt),
                      'payload_sha256': sha(binary),
                      'payload_bytes': binary.stat().st_size,
                      'support_by_copy': summary['support_by_copy']}), flush=True)


if __name__ == '__main__':
    main()
