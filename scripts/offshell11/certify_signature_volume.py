#!/usr/bin/env python3
"""Exact Clifford-volume control for the chosen opposite-signature phase."""
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
layout = json.loads((ROOT / 'docs/11d-offshell-work/P00/legacy-layouts.json').read_text())['formats']['H1760MJ1']
path = ROOT / layout['path']
assert path.stat().st_size == layout['expected_bytes']
assert hashlib.sha256(path.read_bytes()).hexdigest() == layout['sha256']
with path.open('rb') as stream:
    stream.seek(8 + 2 * 1024 * 8)
    raw = stream.read(11 * 1024)
assert len(raw) == 11 * 1024


def action(axis, spin):
    hits = [(out, int.from_bytes(raw[axis * 1024 + out * 32 + spin:axis * 1024 + out * 32 + spin + 1], 'little', signed=True))
            for out in range(32) if raw[axis * 1024 + out * 32 + spin]]
    assert len(hits) == 1 and abs(hits[0][1]) == 1
    return hits[0]


volume = []
for spin in range(32):
    state, coefficient = spin, 1
    for axis in reversed(range(11)):
        state, sign = action(axis, state)
        coefficient *= sign
    volume.append((state, coefficient))
assert volume == [(spin, -1) for spin in range(32)]

even_checked = 0
for first in range(11):
    for second in range(first + 1, 11):
        for spin in range(32):
            middle, sign_second = action(second, spin)
            _, sign_first = action(first, middle)
            assert abs(-sign_first * sign_second) == 1
        even_checked += 1
assert even_checked == 55

# For Gamma_P^a=i Gamma_I^a, the paper-signature volume is i I.
# Any ordinary antilinear involution commuting with every Gamma_P^a
# would have to fix that central i I, but antilinearity sends it to -i I.
# The even Spin generators contain two such phases and remain real.
print(json.dumps({
    'schema': 'offshell11-signature-volume-v1',
    'basis_sha256': layout['sha256'],
    'stored_gamma_volume': '-I_32',
    'chosen_source_gamma_phase': 'i',
    'chosen_source_gamma_volume': '+i I_32',
    'gamma_commuting_ordinary_antilinear_reality_possible': False,
    'even_spin_generator_phase': '-1',
    'even_spin_generators_tested': even_checked,
    'scope': 'chosen complex gamma realization only; no obstruction to a real Spin module or Majorana condition',
}, sort_keys=True, indent=2))
