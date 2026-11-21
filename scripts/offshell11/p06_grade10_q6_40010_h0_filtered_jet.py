#!/usr/bin/env python3
"""Exact common-parameter h0 split jet for grade10 q6 40010."""
from __future__ import annotations

import hashlib
import json
import math
import struct
import subprocess
from pathlib import Path

from p06_grade14_first_hook_common_jets import transform
from p06_grade16_aux_hook_independent_audit import reconstruct
from p06_grade18_hook_common_parameter_jets import formal_from_theta
from p06_psi_gamma_traceless_highest import source_step

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
LONG = P06 / 'actual-image-curvature-fourform-grade10-q6-theta22-40010-longitudinal.json'
OPTIONS = P06 / 'actual-image-curvature-fourform-grade14-q1-h8-inverse-rotor-options.bin'
EXE = ROOT / 'results/p06_grade14_filtered_rotor_generic'
FORMAL = P06 / 'actual-image-curvature-fourform-grade10-q6-theta22-40010-common-formal.bin'
SAMPLE = P06 / 'actual-image-curvature-fourform-grade10-q6-theta22-40010-h0-rotor-sample.bin'
SAMPLE_OUT = P06 / 'actual-image-curvature-fourform-grade10-q6-theta22-40010-h0-rotor-sample-out.bin'
NUMERATOR = P06 / 'actual-image-curvature-fourform-grade10-q6-theta22-40010-h0-rotor-numerator.bin'
SPLIT = P06 / 'actual-image-curvature-fourform-grade10-q6-theta22-40010-common-h0-split.bin'
OUT = P06 / 'actual-image-curvature-fourform-grade10-q6-theta22-40010-h0-filtered-jet.json'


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
    longitudinal = json.loads(LONG.read_text())
    assert longitudinal['passed'] and longitudinal['formal_degree'] == 10
    formal_cyclic = read(ROOT / longitudinal['payload'], b'P06PSGH1')
    theta = reconstruct(formal_cyclic, 22, -1)
    for root in (2, 1, 0):
        theta = source_step(theta, root, False)
    assert theta
    formal = formal_from_theta(theta, 22)
    assert formal and all(mask.bit_count() == 10 for mask in formal)
    write(FORMAL, b'P06F14I1', formal)
    packed = struct.unpack('<128i', OPTIONS.read_bytes())
    options = {i: [(packed[4*i], packed[4*i+1]),
                   (packed[4*i+2], packed[4*i+3])] for i in range(32)}
    sample = dict(list(sorted(formal.items()))[:8])
    write(SAMPLE, b'P06F14I1', sample)
    subprocess.run([str(EXE), str(SAMPLE), str(OPTIONS), str(SAMPLE_OUT), '0'],
                   check=True, capture_output=True)
    expected = {mask: value for mask, value in transform(sample, options).items()
                if (mask & 65535).bit_count() == 0}
    assert read(SAMPLE_OUT, b'P06F14O1') == expected
    run = subprocess.run([str(EXE), str(FORMAL), str(OPTIONS), str(NUMERATOR), '0'],
                         check=True, capture_output=True, text=True)
    numerator = read(NUMERATOR, b'P06F14O1')
    assert numerator and all((mask & 65535).bit_count() == 0 for mask in numerator)
    assert all(value % 2 == 0 for value in numerator.values())
    split = {mask: value // 2 for mask, value in numerator.items()}
    write(SPLIT, b'P06H10J1', split)
    q, d, N = 6, 10, 0
    assert q - 1 + N - d // 2 == 0
    report = {
        'schema': 'p06-grade10-q6-40010-h0-filtered-jet-v1',
        'passed': True,
        'common_parameter': "A'=w1 wedge B, B=v2 wedge v3 wedge v4; i_p A'=B/2",
        'source_name': 'q6-theta22-40010',
        'first_height': 0,
        'radical_degree': 0,
        's_order': 0,
        'theta_degree': 22,
        'formal_degree': 10,
        'positive_D5_lowered_support': len(theta),
        'formal_support': len(formal),
        'split_h0_support': len(split),
        'split_h0_gcd': math.gcd(*split.values()),
        'split_first_cell': list(min(split.items())),
        'formal_sha256': sha(FORMAL),
        'sample_output_sha256': sha(SAMPLE_OUT),
        'rotor_numerator_sha256': sha(NUMERATOR),
        'split_payload': str(SPLIT.relative_to(ROOT)),
        'split_payload_sha256': sha(SPLIT),
        'rotor_run': run.stdout.strip(),
        'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                         for path in (LONG, OPTIONS, EXE)},
        'scope': ('Exact first common-parameter h0 jet for one grade10 q6 '
                  '40010 source. No correction exists at negative height, '
                  'but Fhat target nonvanishing and source constraint '
                  'survival are not yet tested.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT), len(formal), len(split), report['split_first_cell'])


if __name__ == '__main__':
    main()
