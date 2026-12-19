#!/usr/bin/env python3
"""Transport the two nonempty old theta-ten radical-grade-ten families."""

import gzip
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_lowering as lower

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    for label in ('36', '84'):
        highest_path = BASE/f'theta10_source_highest_k10_{label}.json'
        highest = json.loads(highest_path.read_text())
        assert highest['passed'] and highest['multiplicity'] == len(highest['basis']) == 1
        stem = f'coupled_vector_320_t4_theta10_old_transport_k10_{label}_0_1_v1'
        out = BASE/f'{stem}.json'
        payload_path = BASE/f'{stem}.json.gz'
        assert not out.exists() and not payload_path.exists()
        summary, payload = lower.transport(label, [{'radical_degree': 10,
                                                     'copy': 0,
                                                     'seed': highest['basis'][0]}])
        assert summary['dimension'] == int(label) and summary['copies'] == 1
        with payload_path.open('wb') as raw:
            with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                               mtime=0, compresslevel=6) as gz:
                gz.write(json.dumps({'schema': 'coupled-vector-320-t4-theta10-old-transport-payload-v1',
                                     'radical_degree': 10, 'external_type': label,
                                     'copies': [0], 'rows': payload},
                                    separators=(',', ':')).encode())
        report = {'schema': 'coupled-vector-320-t4-theta10-old-transport-batch-v1',
                  'passed': True, 'radical_degree': 10, 'external_type': label,
                  'copies': [0], 'summary': summary,
                  'payload': str(payload_path.relative_to(ROOT)),
                  'payload_sha256': sha(payload_path),
                  'payload_bytes': payload_path.stat().st_size,
                  'bindings': {str(path.relative_to(ROOT)): sha(path)
                               for path in (highest_path, Path(lower.__file__), Path(__file__))},
                  'boundary': 'Exact abstract external transport only. Physical frame and fourth-order image remain separate.'}
        out.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
        print(json.dumps({'receipt': str(out.relative_to(ROOT)), 'sha256': sha(out),
                          'support': summary['support_by_copy'],
                          'payload_bytes': report['payload_bytes']}), flush=True)


if __name__ == '__main__':
    main()
