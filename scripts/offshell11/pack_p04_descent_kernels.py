#!/usr/bin/env python3
"""Pack candidate gauge-preserving Clifford maps for exact GPU verification."""
from pathlib import Path
import hashlib
import json

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'docs/11d-offshell-work/P04/charge-channels-20261030'
SAMPLED = json.loads((BASE / 'sampled-gauge-descent.json').read_text())


def main():
    counts = [len(g['candidate_integer_kernel']) for g in SAMPLED['results']]
    assert counts == [7, 9, 10]
    coefficients = bytearray()
    for group in SAMPLED['results']:
        vectors = group['candidate_integer_kernel']
        for vector in vectors + [[0] * group['basis_dimension'] for _ in range(10 - len(vectors))]:
            assert all(-128 <= value <= 127 for value in vector)
            coefficients.extend(value & 255 for value in vector + [0] * (14 - len(vector)))
    data = b'P04DSC1\0' + bytes(counts) + coefficients
    assert len(data) == 8 + 3 + 3 * 10 * 14
    path = BASE / 'descent-kernels.bin'
    path.write_bytes(data)
    receipt = {'schema': 'offshell11-p04-descent-kernels-pack-v1',
               'sampled_receipt_sha256': hashlib.sha256((BASE / 'sampled-gauge-descent.json').read_bytes()).hexdigest(),
               'counts': counts, 'bytes': len(data), 'sha256': hashlib.sha256(data).hexdigest(),
               'layout': '8-byte magic, three u8 counts, 3x10x14 signed i8 coefficients'}
    (BASE / 'descent-kernels-pack.json').write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(json.dumps(receipt, sort_keys=True))


if __name__ == '__main__':
    main()
