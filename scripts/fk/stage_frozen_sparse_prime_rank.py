#!/usr/bin/env python3
"""Write exact F257 COO directly from a literal highest-weight sparse stage."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import struct
import numpy as np

P = 257


def stage(path, case, out):
    src = json.loads(path.read_text())['cases'][case]
    raw = path.parent/src['compact_file']
    if sha256(raw.read_bytes()).hexdigest() != src['compact_file_sha256']:
        raise ValueError('compact input digest mismatch')
    m, n = src['shape']
    if m*n >= 2**48:
        raise ValueError('coordinate width exceeds FKRCOO01 range')
    with np.load(raw, allow_pickle=False) as q:
        offsets = q['indptr'].astype(np.int64)
        r = q['indices'].astype(np.uint64)
        vals = q['coefficients'].astype(np.int64) % P
    if (len(offsets) != n+1 or offsets[0] != 0 or len(r) != len(vals) or
            offsets[-1] != len(r) or len(r) != src['exact_nonzero_coefficients'] or
            np.any(offsets[1:] < offsets[:-1]) or np.any(r >= m)):
        raise ValueError('invalid literal COO shape')
    c = np.repeat(np.arange(n, dtype=np.uint64), np.diff(offsets))
    ij = c*m + r
    if np.any(ij[1:] <= ij[:-1]):
        raise ValueError('literal coordinates must be unique and column-major sorted')
    mask = vals != 0
    words = ((ij[mask] << 16) | vals[mask].astype(np.uint64)).astype('<u8', copy=False)
    with out.open('wb') as f:
        f.write(struct.pack('<8sQ', b'FKRCOO01', len(words)))
        words.tofile(f)
    return dict(shape=[m, n], prime=P, nonzero=len(words), expected_nullity=src['expected_nullity'],
                input_sha256=src['compact_file_sha256'], output_sha256=sha256(out.read_bytes()).hexdigest())


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage', type=Path)
    p.add_argument('case')
    p.add_argument('out', type=Path)
    a = p.parse_args()
    print(json.dumps(stage(a.stage, a.case, a.out), sort_keys=True))
