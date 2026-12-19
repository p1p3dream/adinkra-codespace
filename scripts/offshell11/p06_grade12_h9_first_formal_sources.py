#!/usr/bin/env python3
"""The seven first-height h9 grade12 Z3-family sources in CUDA normalization."""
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
Q1 = P06 / 'actual-image-curvature-fourform-grade12-q1-theta14-00100-copies.json'
Q3 = P06 / 'actual-image-curvature-fourform-grade12-q3-theta18-00100-copies.json'
OUT = P06 / 'actual-image-curvature-fourform-grade12-h9-first-formal-sources.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    full, q1, q3 = [json.loads(path.read_text()) for path in (FULL, Q1, Q3)]
    assert all(x['passed'] for x in (full, q1, q3))
    specs = [
        ('q1-theta14-00100', 1, 14, P06 / 'actual-image-curvature-fourform-grade12-q1-theta14-00100-longitudinal.bin'),
        ('q1-theta14-00100-extra', 1, 14, ROOT / next(x for x in q1['entries'] if x['copy'] == 1)['payload']),
        ('q3-theta18-00100', 3, 18, P06 / 'actual-image-curvature-fourform-grade12-q3-theta18-00100-longitudinal.bin'),
        ('q3-theta18-00100-extra', 3, 18, ROOT / next(x for x in q3['entries'] if x['copy'] == 1)['payload']),
        ('q5-theta22-00100', 5, 22, P06 / 'actual-image-curvature-fourform-grade12-q5-theta22-00100-longitudinal.bin'),
        ('q7-theta26-00100', 7, 26, P06 / 'actual-image-curvature-fourform-grade12-q7-theta26-00100-longitudinal.bin'),
        ('q9-theta30-00100', 9, 30, P06 / 'actual-image-curvature-fourform-grade12-q9-theta30-00100-longitudinal.bin'),
    ]
    entries = []
    inputs = [FULL, Q1, Q3]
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
                        'first_radical_degree': radical, 's_order': s_order,
                        'height': 9, 'formal_support': len(formal),
                        'first_cell': list(min(formal.items())),
                        'cuda_payload': str(payload.relative_to(ROOT)),
                        'cuda_payload_sha256': sha(payload),
                        'formal_payload': str(out.relative_to(ROOT)),
                        'formal_payload_sha256': sha(out)})
        inputs.append(payload)
        print(name, len(formal), flush=True)
    assert all(x['name'] in full['ordered_columns'] for x in entries)
    report = {'schema': 'p06-grade12-h9-first-formal-sources-v1', 'passed': True,
              'common_parameter': "A'=w1 wedge B, i_p A'=B/2; target contraction must divide by 2",
              'entries': entries,
              'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in inputs},
              'scope': 'Seven first-h9 CUDA-normalized longitudinal source columns, exact B=v2v3v4 D5 lowering and cyclic formal adapter. Later h5-source jets, Fhat targets and h8 corrections remain separate.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
