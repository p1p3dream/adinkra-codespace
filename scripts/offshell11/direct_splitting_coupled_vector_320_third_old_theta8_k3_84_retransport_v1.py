#!/usr/bin/env python3
"""Rebuild k3/84 copies skipped only for the older residual support."""

import gzip
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_lowering as lower

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
HIGHEST = BASE/'theta8_highest_k3_84.json'
OUT = BASE/'coupled_third_old_theta8_transport_k3_84_12_15_v1.json'
PAYLOAD = BASE/'coupled_third_old_theta8_transport_k3_84_12_15_v1.json.gz'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    highest = json.loads(HIGHEST.read_text())
    assert highest['passed'] and highest['multiplicity'] == 15
    columns = [{'radical_degree': 3, 'copy': j,
                'seed': highest['basis'][j]} for j in (12, 13, 14)]
    summary, rows = lower.transport('84', columns)
    encoded = json.dumps({'schema': 'direct-splitting-coupled-third-old-theta8-retransport-payload-v1',
                          'k': 3, 'label': '84', 'copies': [12, 13, 14],
                          'rows': rows}, separators=(',', ':')).encode()
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(encoded)
    report = {
        'schema': 'direct-splitting-coupled-third-old-theta8-retransport-v1',
        'passed': True,
        'k': 3,
        'label': '84',
        'copies': [12, 13, 14],
        'summary': summary,
        'payload': str(PAYLOAD.relative_to(ROOT)),
        'payload_sha256': sha(PAYLOAD),
        'bindings': {str(p.relative_to(ROOT)): sha(p)
                     for p in (HIGHEST, Path(lower.__file__), Path(__file__))},
        'boundary': ('Copies 12 through 14 were skipped for the old theta7 '
                     'residual only. This exact alternate-path transport '
                     'makes them available for the new third-order residual.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'payload_bytes': PAYLOAD.stat().st_size,
                      'support_by_copy': summary['support_by_copy']}))


if __name__ == '__main__':
    main()
