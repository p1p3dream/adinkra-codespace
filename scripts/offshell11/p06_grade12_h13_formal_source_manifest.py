#!/usr/bin/env python3
"""Formal sources reaching h13 from the grade12 h9 family."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
FIRST = P06 / 'actual-image-curvature-fourform-grade12-h9-first-formal-sources.json'
LATER = P06 / 'actual-image-curvature-fourform-grade12-h9-later-formal-sources.json'
OUT = P06 / 'actual-image-curvature-fourform-grade12-h13-thirteen-formal-source-manifest.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    first, later = [json.loads(path.read_text()) for path in (FIRST, LATER)]
    assert first['passed'] and later['passed']
    entries = []
    inputs = [FIRST, LATER]
    for old in first['entries'] + later['entries']:
        d = old['formal_degree']
        n = old.get('first_radical_degree', old.get('radical_degree')) + 2
        if n > d:
            assert old['name'] == 'q9-theta30-00100'
            continue
        assert n + 2 * (old['s_order'] + 1) == 13
        path = ROOT / old['formal_payload']
        assert sha(path) == old['formal_payload_sha256']
        entries.append({'name': old['name'], 'formal_degree': d,
                        'radical_degree': n, 's_order': old['s_order'] + 1,
                        'height': 13, 'formal_support': old['formal_support'],
                        'formal_payload': old['formal_payload'],
                        'formal_payload_sha256': old['formal_payload_sha256']})
        inputs.append(path)
    assert len(entries) == 13 and len({e['name'] for e in entries}) == 13
    report = {'schema': 'p06-grade12-h13-thirteen-formal-source-manifest-v1',
              'passed': True, 'entries': entries,
              'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in inputs},
              'scope': 'The next boost block of all h9 source columns with formal degree at least three. No target, correction or selector inference.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
