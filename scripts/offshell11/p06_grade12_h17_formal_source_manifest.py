#!/usr/bin/env python3
"""Next boost block of grade-12 h13 normalized source columns."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
H11 = P06 / 'actual-image-curvature-fourform-grade12-h13-thirteen-formal-source-manifest.json'
OUT = P06 / 'actual-image-curvature-fourform-grade12-h17-eleven-formal-source-manifest.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    prior = json.loads(H11.read_text())
    assert prior['passed'] and len(prior['entries']) == 13
    entries = []
    inputs = [H11]
    for source in prior['entries']:
        degree = source['formal_degree']
        radial = source['radical_degree'] + 2
        if radial > degree:
            assert source['name'] in {'q7-theta26-00100', 'q7-theta26-20100-copy1'}
            continue
        s_order = source['s_order'] + 1
        assert radial + 2 * s_order == 17
        path = ROOT / source['formal_payload']
        assert sha(path) == source['formal_payload_sha256']
        entries.append({
            'name': source['name'],
            'formal_degree': degree,
            'radical_degree': radial,
            's_order': s_order,
            'height': 17,
            'formal_support': source['formal_support'],
            'formal_payload': source['formal_payload'],
            'formal_payload_sha256': source['formal_payload_sha256'],
        })
        inputs.append(path)
    assert len(entries) == 11 and len({e['name'] for e in entries}) == 11
    report = {
        'schema': 'p06-grade12-h17-eleven-formal-source-manifest-v1',
        'passed': True,
        'entries': entries,
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in inputs},
        'scope': 'Next boost block of eleven h11 source coordinates, excluding both q7 formal degree six columns whose required radial degree seven is impossible. No h15 target, correction or selector inference.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
