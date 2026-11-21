#!/usr/bin/env python3
"""Pack only the pinned first-slice coefficient blocks for the GPU diagnostic."""
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LAYOUT = json.loads((ROOT / 'docs/11d-offshell-work/P00/legacy-layouts.json').read_text())['formats']
BLOCKS = [
    ('QGAUGEP1', 0, 231 * 352 * 4),
    ('QGAUGEP1', 1, 352 * 231 * 4),
    ('EQSUSYP1', 1, 352 * 352 * 2),
    ('FERMEUH1', 1, 352 * 352 * 2),
    ('FERMEUH1', 2, 32 * 352 * 4),
    ('BOSGAUH1', 0, 66 * 231 * 8),
    ('BOSGAUH1', 1, 4),
]


def main(out):
    verified = {}
    for key in {row[0] for row in BLOCKS}:
        meta = LAYOUT[key]
        path = ROOT / meta['path']
        assert path.stat().st_size == meta['expected_bytes'], key
        digest = hashlib.sha256()
        with path.open('rb') as stream:
            for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b''):
                digest.update(chunk)
        assert digest.hexdigest() == meta['sha256'], key
        verified[key] = digest.hexdigest()
    out = Path(out)
    records = []
    with out.open('wb') as dst:
        for key, index, size in BLOCKS:
            meta = LAYOUT[key]
            src = ROOT / meta['path']
            offset = meta['arrays'][index]['offset']
            with src.open('rb') as stream:
                stream.seek(offset)
                data = stream.read(size)
            assert len(data) == size
            dst.write(data)
            records.append({'source': key, 'array': meta['arrays'][index]['name'],
                            'source_offset': offset, 'packed_offset': dst.tell() - size,
                            'bytes': size, 'sha256': hashlib.sha256(data).hexdigest()})
    assert int.from_bytes(out.read_bytes()[-4:], 'little', signed=True) == 1
    receipt = {'schema': 'offshell11-p02-first-slice-pack-v1',
               'slice': {'charges': [0, 0], 'momentum': 0},
               'source_sha256': verified, 'blocks': records,
               'packed_bytes': out.stat().st_size,
               'packed_sha256': hashlib.sha256(out.read_bytes()).hexdigest()}
    out.with_suffix(out.suffix + '.json').write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(json.dumps(receipt, sort_keys=True))


if __name__ == '__main__':
    main(sys.argv[1])
