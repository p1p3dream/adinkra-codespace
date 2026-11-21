#!/usr/bin/env python3
"""Exact first h2 split jets for the three primitive grade10 q5 hooks."""
from __future__ import annotations

import hashlib
import json
import math
import struct
import subprocess
from pathlib import Path

from p06_grade14_first_hook_common_jets import transform
from p06_grade18_hook_common_parameter_jets import formal_from_theta
from p06_psi_gamma_traceless_highest import source_step

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
COPIES = P06 / 'actual-image-curvature-fourform-grade10-q5-theta20-30010-copies.json'
HIGH = P06 / 'actual-image-curvature-fourform-grade10-q5-theta20-40100-longitudinal.json'
HEIGHT = P06 / 'actual-image-curvature-fourform-grade10-h2-filtered-height-inventory.json'
OPTIONS = P06 / 'actual-image-curvature-fourform-grade14-q1-h8-inverse-rotor-options.bin'
EXE = ROOT / 'results/p06_grade14_filtered_rotor_generic'
OUT = P06 / 'actual-image-curvature-fourform-grade10-q5-h2-filtered-jets.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path: Path, magic: bytes) -> dict[int, int]:
    blob = path.read_bytes()
    assert blob[:8] == magic
    count = struct.unpack_from('<I', blob, 8)[0]
    assert len(blob) == 12 + 12 * count
    return dict(struct.unpack_from('<Iq', blob, 12 + 12 * i)
                for i in range(count))


def write(path: Path, magic: bytes, state: dict[int, int]) -> None:
    path.write_bytes(magic + struct.pack('<I', len(state)) +
                     b''.join(struct.pack('<Iq', mask, value)
                              for mask, value in sorted(state.items())))


def main() -> None:
    copies, high, height = (json.loads(path.read_text())
                            for path in (COPIES, HIGH, HEIGHT))
    assert copies['passed'] and high['passed'] and height['passed']
    assert sha(OPTIONS) == '4cdcc8c6cfa0dc06279f2a8f5dd546c5395df4c34ff8f59c03b5b227be834b70'
    packed = struct.unpack('<128i', OPTIONS.read_bytes())
    opts = {i: [(packed[4*i], packed[4*i+1]),
                (packed[4*i+2], packed[4*i+3])] for i in range(32)}
    sources = []
    for entry in copies['entries']:
        sources.append((f"q5-theta20-30010-copy{entry['copy']}",
                        ROOT / entry['positive_D5'], entry['positive_D5_sha256']))
    sources.append(('q5-theta20-40100', ROOT / high['positive_D5'],
                    high['positive_D5_sha256']))
    assert len(sources) == 3
    entries = []
    for name, positive_path, source_hash in sources:
        assert sha(positive_path) == source_hash
        positive = read(positive_path, b'P06G10L1')
        for root in (2, 1, 0):
            positive = source_step(positive, root, False)
        assert positive
        formal = formal_from_theta(positive, 20)
        assert formal and all(mask.bit_count() == 12 for mask in formal)
        formal_path = P06 / f'actual-image-curvature-fourform-grade10-{name}-common-formal.bin'
        write(formal_path, b'P06F14I1', formal)
        sample = dict(list(sorted(formal.items()))[:8])
        sample_path = P06 / f'actual-image-curvature-fourform-grade10-{name}-h2-rotor-sample.bin'
        sample_output = P06 / f'actual-image-curvature-fourform-grade10-{name}-h2-rotor-sample-out.bin'
        write(sample_path, b'P06F14I1', sample)
        subprocess.run([str(EXE), str(sample_path), str(OPTIONS),
                        str(sample_output), '2'], check=True, capture_output=True)
        expected = {mask: value for mask, value in transform(sample, opts).items()
                    if (mask & 65535).bit_count() == 2}
        assert read(sample_output, b'P06F14O1') == expected
        numerator_path = P06 / f'actual-image-curvature-fourform-grade10-{name}-common-h2-rotor-numerator.bin'
        run = subprocess.run([str(EXE), str(formal_path), str(OPTIONS),
                              str(numerator_path), '2'], check=True,
                             capture_output=True, text=True)
        numerator = read(numerator_path, b'P06F14O1')
        assert numerator and all((mask & 65535).bit_count() == 2 and
                                 mask.bit_count() == 12 for mask in numerator)
        assert all(value % 2 == 0 for value in numerator.values())
        actual = {mask: value // 2 for mask, value in numerator.items()}
        payload = P06 / f'actual-image-curvature-fourform-grade10-{name}-common-h2-split.bin'
        write(payload, b'P06H10J1', actual)
        q, d, n = 5, 12, 2
        exponent = q - 1 + n - d // 2
        assert exponent == 0
        entries.append({
            'name': name, 'theta_degree': 20, 'formal_degree': d,
            'momentum_degree': q, 'radical_degree': n,
            's_order': 0, 'height': n, 'positive_D5_sha256': source_hash,
            'positive_D5_lowered_support': len(positive),
            'formal_support': len(formal), 'split_h2_support': len(actual),
            'split_h2_gcd': math.gcd(*actual.values()),
            'first_cell': list(min(actual.items())),
            'sample_output_sha256': sha(sample_output),
            'rotor_run': run.stdout.strip(),
            'formal_sha256': sha(formal_path),
            'numerator_sha256': sha(numerator_path),
            'split_payload': str(payload.relative_to(ROOT)),
            'split_payload_sha256': sha(payload),
        })
        print(name, len(formal), len(actual), flush=True)
    receipt = {
        'schema': 'p06-grade10-q5-h2-filtered-jets-v1', 'passed': True,
        'common_parameter': "A'=w1 wedge B, B=v2 wedge v3 wedge v4, p=v1+s w1, i_p A'=B/2",
        'normalization': 'Each integer inverse-rotor split numerator is divided by 2 for the common regular parameter.',
        'entries': entries,
        'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                         for path in (COPIES, HIGH, HEIGHT, OPTIONS, EXE)},
        'scope': 'Exact first h2 N2 source jets for three primitive q5 theta20 hooks. No Fhat target rank, ambient h1 correction or selector inference.',
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(sha(OUT), flush=True)


if __name__ == '__main__':
    main()
