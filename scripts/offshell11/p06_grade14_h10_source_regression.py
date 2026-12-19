#!/usr/bin/env python3
"""Regress h10 formal sources against independently sealed h6 blocks."""
from __future__ import annotations

import hashlib
import json
import subprocess
from pathlib import Path

from p06_grade14_h8_q1_dual_target_probe import read

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
H10 = P06 / 'actual-image-curvature-fourform-grade14-h10-six-source-filtered-jets.json'
H6Q2 = P06 / 'actual-image-curvature-fourform-grade14-q2-h6-filtered-jets.json'
H6G = P06 / 'actual-image-curvature-fourform-grade14-h6-geometric-jets.json'
OPTIONS = P06 / 'actual-image-curvature-fourform-grade14-q2-h6-inverse-rotor-options.bin'
EXE = ROOT / 'results/p06_grade14_filtered_rotor_generic'
OUT = P06 / 'actual-image-curvature-fourform-grade14-h10-source-regression.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    h10 = json.loads(H10.read_text())
    h6q2 = json.loads(H6Q2.read_text())
    h6g = json.loads(H6G.read_text())
    assert all(item['passed'] for item in (h10, h6q2, h6g))
    q2 = {entry['name']: entry for entry in h6q2['entries']}
    geometric = {entry['name']: entry for entry in h6g['entries']}
    entries = []
    for item in h10['entries']:
        name = item['name']
        formal_path = P06 / f'actual-image-curvature-fourform-grade14-{name}-common-formal.bin'
        assert sha(formal_path) == item['formal_sha256']
        if name in q2:
            previous = q2[name]
            assert previous['formal_sha256'] == item['formal_sha256']
            assert sha(ROOT / previous['payload']) == previous['payload_sha256']
            method = 'byte-identical formal source to sealed q2 h6 stream'
        else:
            previous = geometric[name]
            temp = P06 / f'actual-image-curvature-fourform-grade14-{name}-h6-regression-numerator.bin'
            subprocess.run([str(EXE), str(formal_path), str(OPTIONS), str(temp),
                            str(previous['radical_degree'])], check=True, capture_output=True)
            numerator = read(temp, b'P06F14O1')
            assert all(value % 2 == 0 for value in numerator.values())
            observed = {mask: value//2 for mask, value in numerator.items()}
            sealed = read(ROOT / previous['payload'], b'P06H14J1')
            assert observed == sealed
            method = 'exact complete old-N filtered-rotor equality to sealed geometric h6 block'
        entries.append({'name': name, 'formal_sha256': sha(formal_path),
                        'h6_payload_sha256': previous['payload_sha256'],
                        'h10_payload_sha256': item['payload_sha256'],
                        'method': method})
    receipt = {'schema': 'p06-grade14-h10-source-regression-v1', 'passed': True,
               'entries': entries,
               'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                                for path in (H10, H6Q2, H6G, OPTIONS, EXE)},
               'scope': 'Exact source normalization regression between h6 and h10 blocks. It does not validate h10 target or selector correction.'}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
