#!/usr/bin/env python3
"""Necessary first h0 selector row for the unique grade10 q6 channel."""
from __future__ import annotations

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
from p06_grade16_q4_h1_selector_gate import target_row

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
HOM = P06 / 'actual-image-curvature-fourform-grade10-regular-hom-inventory.json'
LONG = P06 / 'actual-image-curvature-fourform-grade10-q6-theta22-40010-longitudinal.json'
JET = P06 / 'actual-image-curvature-fourform-grade10-q6-theta22-40010-h0-filtered-jet.json'
OUT = P06 / 'actual-image-curvature-fourform-grade10-q6-theta22-40010-h0-selector-gate.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_split(path: Path) -> dict[int, int]:
    blob = path.read_bytes()
    assert blob[:8] == b'P06H10J1'
    count = struct.unpack_from('<I', blob, 8)[0]
    assert len(blob) == 12 + 12 * count
    return dict(struct.unpack_from('<Iq', blob, 12 + 12 * i)
                for i in range(count))


def forward(source: dict[int, int], rotor: np.ndarray) -> dict[int, int]:
    options = [[(row, int(rotor[row, col])) for row in range(32)
                if rotor[row, col]] for col in range(32)]
    assert all(len(x) == 2 for x in options)
    result = defaultdict(int)
    for mask, value in source.items():
        assert mask.bit_count() == 10
        state = {0: value}  # 2^(10/2) common integer rotor scale cancels here.
        for old in range(32):
            if not (mask >> old & 1):
                continue
            next_state = defaultdict(int)
            for word, coefficient in state.items():
                for new, factor in options[old]:
                    if word >> new & 1:
                        continue
                    sign = -1 if (word >> (new + 1)).bit_count() % 2 else 1
                    next_state[word | (1 << new)] += coefficient * factor * sign
            state = {word: coefficient for word, coefficient in next_state.items()
                     if coefficient}
        for word, coefficient in state.items():
            result[word] += coefficient
    return {word: coefficient for word, coefficient in result.items()
            if coefficient}


def main() -> None:
    hom, longitudinal, jet = [json.loads(path.read_text())
                               for path in (HOM, LONG, JET)]
    assert all(record['passed'] for record in (hom, longitudinal, jet))
    assert hom['source_dimension'] == 38
    h0 = hom['unique_possible_h0_channel']
    assert (h0['theta'], h0['momentum_degree'], h0['irrep'],
            h0['hom_multiplicity']) == (22, 6, '40010', 1)
    assert all(row['first_height_lower_bound'] >= 2
               for row in hom['complete_irrep_rows'] if row != h0)
    assert jet['split_h0_support'] == 34 and jet['first_height'] == 0
    split_path = ROOT / jet['split_payload']
    assert sha(split_path) == jet['split_payload_sha256']
    split = load_split(split_path)
    gamma_raw = fock.GAMMA.read_bytes()
    assert gamma_raw[:8] == b'SQPGATE1'
    gamma = np.frombuffer(gamma_raw, dtype='<i2', count=11*32*32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    rotor = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    unit = forward(split, rotor)
    assert len(unit) == 34816
    prepared = fock.terms(sorted(unit.items()))
    pbw = fock.load_pbw()
    inverse = {state: index for index, state in enumerate(pbw[0])}
    input_state, output_state = 32389, 28566
    value, after_count, output_count = target_row(
        prepared, unit, input_state, output_state, pbw, inverse)
    assert (value, after_count, output_count) == (473932800, 48, 2)
    mutation = None
    for mask in sorted(split):
        one = forward({mask: 1}, rotor)
        delta = target_row(fock.terms(sorted(one.items())), one,
                           input_state, output_state, pbw, inverse)[0]
        if delta:
            mutation = {'split_mask': mask, 'original_coefficient': split[mask],
                        'delta_if_plus_one': delta}
            break
    assert mutation is not None
    report = {
        'schema': 'p06-grade10-q6-40010-h0-selector-gate-v1',
        'passed': True,
        'complete_abstract_regular_source_dimension': 38,
        'unique_possible_h0_source': h0,
        'common_parameter': "A'=w1 wedge(v2 wedge v3 wedge v4); i_p A'=B/2",
        'operator_order': 'right Q on input, then T, then full left Fhat',
        'h0_split_terms': len(split),
        'h0_unit_terms': len(unit),
        'full_Fhat_T_right_Q_row': {
            'literal_input_output': [input_state, output_state],
            'value': value,
            'after_T_support': after_count,
            'Fhat_output_support': output_count,
        },
        'one_coefficient_mutation': mutation,
        'negative_height_regular_correction_absent': True,
        'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                         for path in (HOM, LONG, JET, split_path, fock.GAMMA, fock.PBW)},
        'scope': ('A necessary first-selector gate on the complete abstract '
                  '38-channel homogeneous grade10 strict regular-G4 family: '
                  'the unique q6 theta22 40010 h0 coefficient must vanish '
                  'for any selector-compatible source on this common physical '
                  'parameter. The full C_sigma kernel and remaining 37 '
                  'channels have not been built, so no family-level no-go '
                  'or off-shell conclusion follows.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT), value, mutation)


if __name__ == '__main__':
    main()
