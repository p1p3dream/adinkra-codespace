#!/usr/bin/env python3
"""Compute grade-three 84 copies omitted by the older support-specific transport."""

import gzip
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_lowering as lower

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
HIGHEST = BASE / 'theta8_highest_k3_84.json'
OUT = BASE / 'coupled_transverse_theta8_k3_84_missing_transport_v1.json'
PAYLOAD = BASE / 'coupled_transverse_theta8_k3_84_missing_transport_v1.json.gz'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    highest = json.loads(HIGHEST.read_text())
    assert highest['passed'] and highest['multiplicity'] == 15
    copies = [12, 13, 14]
    columns = [{'radical_degree': 3, 'copy': j, 'seed': highest['basis'][j]}
               for j in copies]
    summary, rows = lower.transport('84', columns)
    encoded = json.dumps({'schema': 'coupled-transverse-theta8-k3-84-missing-transport-payload-v1',
                          'k': 3, 'label': '84', 'copies': copies, 'rows': rows},
                         separators=(',', ':')).encode()
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(encoded)
    report = {
        'schema': 'direct-splitting-coupled-vector-320-transverse-theta8-k3-84-missing-transport-v1',
        'passed': True,
        'k': 3, 'label': '84', 'copies': copies, 'summary': summary,
        'payload': str(PAYLOAD.relative_to(ROOT)),
        'payload_sha256': sha(PAYLOAD),
        'bindings': {str(p.relative_to(ROOT)): sha(p)
                     for p in (HIGHEST, Path(lower.__file__), Path(__file__))},
        'boundary': ('Full exact external transport for grade-three 84 '
                     'copies 12-14, formerly skipped on an unrelated fixed '
                     'target support. Enables the factor-swapped grade-five '
                     'counterparts. Physical image remains separate.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'payload_sha256': sha(PAYLOAD), 'bytes': PAYLOAD.stat().st_size,
                      'support_by_copy': summary['support_by_copy']}))


if __name__ == '__main__':
    main()
