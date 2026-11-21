#!/usr/bin/env python3
"""Exact common-parameter h10 blocks for the six previously h6-first sources."""
from __future__ import annotations

import hashlib
import json
import struct
import subprocess
from pathlib import Path

import numpy as np

from p06_grade16_aux_hook_independent_audit import reconstruct
from p06_grade18_hook_common_parameter_jets import formal_from_theta
from p06_grade24_h3_f1_probe import GAMMA
from p06_psi_gamma_traceless_highest import source_step

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
PRE = P06 / 'actual-image-curvature-fourform-grade14-h10-conditional-preflight.json'
OPTIONS = P06 / 'actual-image-curvature-fourform-grade14-q2-h6-inverse-rotor-options.bin'
EXE = ROOT / 'results/p06_grade14_filtered_rotor_generic'
OUT = P06 / 'actual-image-curvature-fourform-grade14-h10-six-source-filtered-jets.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path: Path, magic: bytes) -> dict[int, int]:
    blob = path.read_bytes()
    assert blob[:8] == magic
    count = struct.unpack_from('<I', blob, 8)[0]
    assert len(blob) == 12 + 12*count
    return dict(struct.unpack_from('<Iq', blob, 12 + 12*i) for i in range(count))


def write(path: Path, magic: bytes, state: dict[int, int]) -> None:
    path.write_bytes(magic + struct.pack('<I', len(state)) +
                     b''.join(struct.pack('<Iq', mask, value) for mask, value in sorted(state.items())))


def main() -> None:
    pre = json.loads(PRE.read_text())
    assert pre['passed']
    assert OPTIONS.exists() and EXE.exists()
    gamma_blob = GAMMA.read_bytes()
    assert gamma_blob[:8] == b'SQPGATE1'
    gamma = np.frombuffer(gamma_blob, dtype='<i2', count=11*32*32, offset=72).astype(np.int64).reshape(11, 32, 32)
    inverse = np.eye(32, dtype=np.int64) - gamma[0] @ (gamma[1] + gamma[6])
    opts = {i: [(j, int(inverse[j, i])) for j in range(32) if inverse[j, i]] for i in range(32)}
    vals = []
    for i in range(32):
        vals.extend((*next(x for x in opts[i] if x[0] < 16),
                     *next(x for x in opts[i] if x[0] >= 16)))
    assert OPTIONS.read_bytes() == struct.pack('<128i', *vals)
    entries = []
    for item in pre['h10_source_blocks']:
        name = item['name']
        degree = item['formal_degree']
        theta = 32 - degree
        n = item['radical_degree']
        formal_path = P06 / f'actual-image-curvature-fourform-grade14-{name}-common-formal.bin'
        if formal_path.exists():
            formal = read(formal_path, b'P06F14I1')
        else:
            gpu_path = P06 / f'actual-image-curvature-fourform-grade14-{name}-longitudinal.bin'
            gpu = read(gpu_path, b'P06PSGH1')
            positive = reconstruct(gpu, theta, -1)
            for root in (2, 1, 0):
                positive = source_step(positive, root, False)
            formal = formal_from_theta(positive, theta)
            write(formal_path, b'P06F14I1', formal)
        assert formal and all(mask.bit_count() == degree for mask in formal)
        numerator_path = P06 / f'actual-image-curvature-fourform-grade14-{name}-common-h10-rotor-numerator.bin'
        run = subprocess.run([str(EXE), str(formal_path), str(OPTIONS), str(numerator_path), str(n)],
                             check=True, capture_output=True, text=True)
        numerator = read(numerator_path, b'P06F14O1')
        assert numerator and all(mask.bit_count() == degree and (mask & 65535).bit_count() == n
                                 for mask in numerator)
        even = all(value % 2 == 0 for value in numerator.values())
        actual = {mask: value//2 for mask, value in numerator.items()} if even else numerator
        denominator = 1 if even else 2
        payload = P06 / f'actual-image-curvature-fourform-grade14-{name}-common-h10-split.bin'
        write(payload, b'P06H14J1', actual)
        entries.append({'name': name, 'theta_degree': theta, 'formal_degree': degree,
                        'radical_degree': n, 's_order': item['s_order'], 'height': 10,
                        'common_parameter_factor': '1/2 from i_p A prime = B/2',
                        'stored_split_coefficient_denominator': denominator,
                        'formal_terms': len(formal), 'split_h10_terms': len(actual),
                        'first_cell': list(min(actual.items())), 'run': run.stdout.strip(),
                        'formal_sha256': sha(formal_path),
                        'numerator_sha256': sha(numerator_path),
                        'payload': str(payload.relative_to(ROOT)), 'payload_sha256': sha(payload)})
        print(name, len(formal), len(actual), flush=True)
    receipt = {'schema': 'p06-grade14-h10-six-source-filtered-jets-v1', 'passed': True,
               'common_parameter': "A'=w1 wedge (v2 wedge v3 wedge v4), i_p A'=B/2",
               'entries': entries,
               'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                                for path in (PRE, OPTIONS, GAMMA, EXE)},
               'scope': 'Exact first h10 split blocks for six h6-first strict regular sources. The h8 correction gate, h10 target and h9 correction remain open.'}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
