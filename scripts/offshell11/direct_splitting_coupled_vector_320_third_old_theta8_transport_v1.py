#!/usr/bin/env python3
"""Transport complete missing k0/k1 old four-form theta8 channels."""

import argparse
import gzip
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_lowering as lower

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('k', type=int, choices=(0, 1))
    parser.add_argument('label', choices=('36', '84', '126'))
    args = parser.parse_args()
    highest = BASE/f'coupled_third_old_theta8_highest_k{args.k}_{args.label}_v1.json'
    data = json.loads(highest.read_text())
    assert data['passed'] and data['multiplicity'] > 0
    columns = [{'radical_degree': args.k, 'copy': j, 'seed': seed}
               for j, seed in enumerate(data['basis'])]
    summary, payload = lower.transport(args.label, columns)
    stem = f'coupled_third_old_theta8_transport_k{args.k}_{args.label}_v1'
    out = BASE/f'{stem}.json'
    binary = BASE/f'{stem}.json.gz'
    assert not out.exists() and not binary.exists()
    encoded = json.dumps({'schema': 'direct-splitting-coupled-third-old-theta8-transport-payload-v1',
                          'k': args.k, 'label': args.label,
                          'copies': list(range(len(columns))), 'rows': payload},
                         separators=(',', ':')).encode()
    with binary.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(encoded)
    report = {
        'schema': 'direct-splitting-coupled-third-old-theta8-transport-v1',
        'passed': True,
        'k': args.k,
        'label': args.label,
        'copies': list(range(len(columns))),
        'summary': summary,
        'payload': str(binary.relative_to(ROOT)),
        'payload_sha256': sha(binary),
        'bindings': {str(p.relative_to(ROOT)): sha(p)
                     for p in (highest, Path(lower.__file__), Path(__file__))},
        'boundary': ('Exact external Chevalley transport with alternate-route '
                     'checks. Physical conversion and the new third-order '
                     'theta7 target image remain separate.'),
    }
    out.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(out.relative_to(ROOT)), 'sha256': sha(out),
                      'payload_sha256': sha(binary),
                      'payload_bytes': binary.stat().st_size,
                      'support_by_copy': summary['support_by_copy']}))


if __name__ == '__main__':
    main()
