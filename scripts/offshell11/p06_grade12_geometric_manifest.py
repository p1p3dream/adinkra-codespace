#!/usr/bin/env python3
"""Exact nine geometric grade12 regular-G4 source payloads for calibration."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

import numpy as np

from p06_grade16_regular_manifest import pair_source, lift
from p06_grade20_q1_longitudinal_source import GAMMA, OUT, ROOT, reverse32, sign, theta_sign

FINITE = OUT / 'actual-image-curvature-fourform-koszul-finite-presentation.json'
GRADE14 = OUT / 'actual-image-curvature-fourform-grade14-regular-source-manifest.json'
MANIFEST = OUT / 'actual-image-curvature-fourform-grade12-geometric-manifest.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    finite = json.loads(FINITE.read_text())
    grade14 = json.loads(GRADE14.read_text())
    assert finite['passed'] and finite['regular_G4_module_rank'] == 154
    assert grade14['passed'] and (grade14['pairing_B3_Z3'], grade14['pairing_B4_Z4']) == (16, -16)
    primitive = finite['regular_G4_primitive_by_theta_and_momentum']
    count = sum(row['multiplicity'] for row in primitive
                if row['theta'] - 2*row['momentum_degree'] >= 12
                and (row['theta'] - 2*row['momentum_degree'] - 12) % 4 == 0)
    assert count == 29
    gb = GAMMA.read_bytes()
    assert gb[:8] == b'SQPGATE1'
    gamma = np.frombuffer(gb, dtype='<i2', count=11*32*32, offset=72).astype(np.int64).reshape(11, 32, 32)
    charge = np.zeros((32, 32), dtype=np.int64)
    for a in range(32):
        charge[a, 31-a] = sign(a)
    z3 = 8*gamma[6] @ gamma[7] @ gamma[8] @ (-charge)
    z4 = 8*gamma[0] @ gamma[6] @ gamma[7] @ gamma[8] @ (-charge)
    bases = {'00100': pair_source(z3), '00010': pair_source(z4)}
    assert len(bases['00100']) == 2 and len(bases['00010']) == 2
    entries = []
    for q in range(1, 10):
        theta_degree = 12 + 2*q
        formal_degree = 32 - theta_degree
        power = (formal_degree - 2)//2
        assert power == 9-q
        irrep = '00100' if q & 1 else '00010'
        name = f'q{q}-theta{theta_degree}-{irrep}'
        formal = lift(bases[irrep], power)
        assert formal and all(mask.bit_count() == formal_degree for mask in formal)
        theta = {reverse32(mask): value*theta_sign(reverse32(mask), formal_degree)
                 for mask, value in formal.items()}
        assert len(theta) == len(formal)
        assert all(formal[reverse32(mask)] == value*theta_sign(mask, formal_degree)
                   for mask, value in theta.items())
        payload = OUT / f'actual-image-curvature-fourform-grade12-{name}-longitudinal.bin'
        payload.write_bytes(b'P06PSGH1' + struct.pack('<I', len(theta)) +
                            b''.join(struct.pack('<Iq', mask, value) for mask, value in sorted(theta.items())))
        mutant = payload.with_name(payload.stem + '-mutant.bin')
        blob = bytearray(payload.read_bytes())
        first_mask, first_value = struct.unpack_from('<Iq', blob, 12)
        struct.pack_into('<q', blob, 16, first_value + 1)
        mutant.write_bytes(blob)
        assert mutant.read_bytes()[24:] == payload.read_bytes()[24:]
        entries.append({'name': name, 'theta_degree': theta_degree,
                        'momentum_degree': q, 's_power': (q-1)//2,
                        'irrep': irrep, 'formal_degree': formal_degree,
                        'L_power': power, 'terms': len(theta),
                        'max_abs_coefficient': max(map(abs, theta.values())),
                        'formal_first': list(min(formal.items())),
                        'theta_first': list(min(theta.items())),
                        'payload': str(payload.relative_to(ROOT)), 'payload_sha256': sha(payload),
                        'mutant': str(mutant.relative_to(ROOT)), 'mutant_sha256': sha(mutant),
                        'mutated_first_coefficient': first_value + 1})
        print(name, len(theta), flush=True)
    receipt = {'schema': 'p06-grade12-geometric-manifest-v1', 'passed': True,
               'complete_regular_source_dimension': count,
               'geometric_calibration_columns': entries,
               'complete_source_payload_export': False,
               'complete_constraint_rank': False,
               'field_input': 'p=z, A=z wedge v1 wedge v2 wedge v3, i_p A=v1 wedge v2 wedge v3, s=1',
               'selector_parameter_guard': "Use A'=w1 wedge B with B=v2 wedge v3 wedge v4, i_p A'=B/2; never substitute p wedge B without its s factor.",
               'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                                for path in (FINITE, GRADE14, GAMMA)},
               'scope': 'Exact nine geometric longitudinal payloads within a 29-dimensional strict regular-G4 grade12 source family. Twenty nongeometric channels, full C_sigma rank and null selector remain open.'}
    MANIFEST.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(sha(MANIFEST))


if __name__ == '__main__':
    main()
