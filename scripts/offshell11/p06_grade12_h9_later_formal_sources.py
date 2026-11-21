#!/usr/bin/env python3
"""Seven h5-source channels contributing their next exact h9 boost block."""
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
FULL = P06 / 'actual-image-curvature-fourform-grade12-full29-stream-rank.json'
H5 = P06 / 'actual-image-curvature-fourform-grade12-h5-seven-source-manifest.json'
OUT = P06 / 'actual-image-curvature-fourform-grade12-h9-later-formal-sources.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    full, h5 = [json.loads(path.read_text()) for path in (FULL, H5)]
    assert full['passed'] and h5['passed']
    specs = [
        ('q3-theta18-10010', 3, 18, P06 / 'actual-image-curvature-fourform-grade12-q3-theta18-10010-longitudinal.bin'),
        *[(f'q3-theta18-20100-copy{i}', 3, 18,
           P06 / f'actual-image-curvature-fourform-grade12-q3-theta18-20100-copy{i}-longitudinal.bin')
          for i in (1, 2, 3)],
        *[(f'q5-theta22-20100-copy{i}', 5, 22,
           P06 / f'actual-image-curvature-fourform-grade16-q3-theta22-20100-copy{i}-longitudinal.bin')
          for i in (1, 3)],
        ('q7-theta26-20100-copy1', 7, 26,
         P06 / 'actual-image-curvature-fourform-grade16-aux-20100-theta26-copy1-cyclic-gpu.bin'),
    ]
    assert [x[0] for x in specs] == [x['name'] for x in h5['entries']]
    entries = []
    inputs = [FULL, H5]
    for name, q, theta, payload in specs:
        positive = reconstruct(read(payload), theta, -1)
        for root in (2, 1, 0):
            positive = source_step(positive, root, False)
        formal = formal_from_theta(positive, theta)
        degree = 32 - theta
        radical = 10 - q
        s_order = (q - 1) // 2
        assert degree == 20 - 2 * q and radical + 2 * s_order == 9
        assert all(mask.bit_count() == degree for mask in formal)
        out = P06 / f'actual-image-curvature-fourform-grade12-{name}-common-h9-formal.bin'
        write(out, formal)
        entries.append({'name': name, 'momentum_degree': q,
                        'theta_degree': theta, 'formal_degree': degree,
                        'radical_degree': radical, 's_order': s_order, 'height': 9,
                        'formal_support': len(formal), 'first_cell': list(min(formal.items())),
                        'cuda_payload': str(payload.relative_to(ROOT)),
                        'cuda_payload_sha256': sha(payload),
                        'formal_payload': str(out.relative_to(ROOT)),
                        'formal_payload_sha256': sha(out)})
        inputs.append(payload)
        print(name, len(formal), flush=True)
    assert all(x['name'] in full['ordered_columns'] for x in entries)
    report = {'schema': 'p06-grade12-h9-later-formal-sources-v1', 'passed': True,
              'entries': entries,
              'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in inputs},
              'scope': 'Seven h5-source channels at their next boost block h9, exact CUDA-normalized positive-D5/cyclic formal source. The s dressing is recorded but not included in the fixed-p longitudinal payload. Target rows and complete h8 correction remain open.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
