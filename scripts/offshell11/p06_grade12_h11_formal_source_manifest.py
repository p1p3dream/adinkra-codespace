#!/usr/bin/env python3
"""All twelve grade12 h7-family source columns at their next h11 boost block."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_grade12_q2_h7_formal_sources import read, write
from p06_grade16_aux_hook_independent_audit import reconstruct
from p06_grade18_hook_common_parameter_jets import formal_from_theta
from p06_psi_gamma_traceless_highest import source_step

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
H7 = P06 / 'actual-image-curvature-fourform-grade12-h7-twelve-source-manifest.json'
BRIDGE = P06 / 'actual-image-curvature-fourform-grade12-h7-geometric-scale-bridge.json'
OUT = P06 / 'actual-image-curvature-fourform-grade12-h11-twelve-formal-source-manifest.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    h7, bridge = [json.loads(path.read_text()) for path in (H7, BRIDGE)]
    assert h7['passed'] and bridge['passed'] and len(h7['entries']) == 12
    generated = {}
    for i in (1, 2):
        name = f'q6-theta24-20010-copy{i}'
        payload = P06 / f'actual-image-curvature-fourform-grade16-aux-20010-theta24-copy{i}-cyclic-gpu.bin'
        positive = reconstruct(read(payload), 24, -1)
        for root in (2, 1, 0):
            positive = source_step(positive, root, False)
        formal = formal_from_theta(positive, 24)
        path = P06 / f'actual-image-curvature-fourform-grade12-{name}-common-h11-formal.bin'
        write(path, formal)
        generated[name] = (path, payload)
    entries = []
    inputs = [H7, BRIDGE]
    for source in h7['entries']:
        name = source['name']
        q = int(name[1:name.index('-')])
        degree = source['formal_degree']
        radial = source['radical_degree'] + 2
        s_order = source['s_order'] + 1
        assert radial + 2 * s_order == 11
        if name in generated:
            path, cuda = generated[name]
            inputs.append(cuda)
        else:
            suffix = ('common-formal-bridge.bin' if name in
                      {'q2-theta16-00010', 'q4-theta20-00010',
                       'q6-theta24-00010', 'q8-theta28-00010'}
                      else 'common-formal.bin')
            path = P06 / f'actual-image-curvature-fourform-grade12-{name}-{suffix}'
            if name.endswith('00010-extra') or name == 'q2-theta16-10100':
                path = P06 / f'actual-image-curvature-fourform-grade12-{name}-common-formal.bin'
        formal = read_formal(path)
        assert all(mask.bit_count() == degree for mask in formal)
        entries.append({'name': name, 'formal_degree': degree,
                        'radical_degree': radial, 's_order': s_order, 'height': 11,
                        'formal_support': len(formal),
                        'formal_payload': str(path.relative_to(ROOT)),
                        'formal_payload_sha256': sha(path)})
        inputs.append(path)
    report = {'schema': 'p06-grade12-h11-twelve-formal-source-manifest-v1', 'passed': True,
              'entries': entries,
              'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in inputs},
              'scope': 'Formal CUDA-normalized source columns for the next h11 boost block of all twelve h7 coordinates. No h11 target, correction or selector inference.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT), [(e['name'], e['formal_support']) for e in entries])


def read_formal(path: Path) -> dict[int, int]:
    blob = path.read_bytes()
    assert blob[:8] == b'P06F14I1'
    return read_generic(blob)


def read_generic(blob: bytes) -> dict[int, int]:
    import struct
    n = struct.unpack_from('<I', blob, 8)[0]
    assert len(blob) == 12 + 12 * n
    return dict(struct.unpack_from('<Iq', blob, 12 + 12 * i) for i in range(n))


if __name__ == '__main__':
    main()
