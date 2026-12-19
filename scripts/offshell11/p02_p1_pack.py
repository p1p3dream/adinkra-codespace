#!/usr/bin/env python3
"""Hash and pack the bounded (alpha,beta,p)=(0,0,1) closure slice."""
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LAYOUT = json.loads((ROOT / 'docs/11d-offshell-work/P00/legacy-layouts.json').read_text())['formats']
BLOCKS = [
    ('QGAUGEP1', 0, 0, 231*352*4),
    ('QGAUGEP1', 1, 1*32*352*231, 352*231*4),
    ('EQSUSYP1', 1, 1*352*352, 352*352*2),
    ('FERMEUH1', 1, 0, 352*352*2),
    ('FERMEUH1', 2, 0, 32*352*4),
    ('BOSGAUH1', 0, 0, 66*231*8),
    ('BOSGAUH1', 1, 1*528, 4),
]

def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()

def main(out):
    out = Path(out)
    if out.exists() or out.with_suffix(out.suffix+'.json').exists():
        raise FileExistsError('refusing to overwrite bounded tranche')
    verified = {}
    for key in sorted({row[0] for row in BLOCKS}):
        meta = LAYOUT[key]
        path = ROOT / meta['path']
        assert path.stat().st_size == meta['expected_bytes'], key
        assert sha(path) == meta['sha256'], key
        verified[key] = meta['sha256']
    records = []
    with out.open('xb') as dst:
        for key, array, element_offset, byte_count in BLOCKS:
            meta = LAYOUT[key]
            source = ROOT / meta['path']
            source_offset = meta['arrays'][array]['offset'] + element_offset * meta['arrays'][array]['element_bytes']
            with source.open('rb') as stream:
                stream.seek(source_offset)
                data = stream.read(byte_count)
            assert len(data) == byte_count
            packed_offset = dst.tell()
            dst.write(data)
            records.append({'source': key, 'array': meta['arrays'][array]['name'],
                            'source_offset': source_offset, 'packed_offset': packed_offset,
                            'bytes': byte_count, 'sha256': hashlib.sha256(data).hexdigest()})
    assert int.from_bytes(out.read_bytes()[-4:], 'little', signed=True) == 1
    receipt = {'schema': 'offshell11-p02-p1-pack-v1',
               'slice': {'charges': [0, 0], 'momentum': 1},
               'source_sha256': verified, 'blocks': records,
               'packed_bytes': out.stat().st_size, 'packed_sha256': sha(out)}
    out.with_suffix(out.suffix+'.json').write_text(json.dumps(receipt, indent=2, sort_keys=True)+'\n')
    print(json.dumps(receipt, sort_keys=True))

if __name__ == '__main__':
    main(sys.argv[1])
