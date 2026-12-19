#!/usr/bin/env python3
"""One exact non-charge-six h7 raw selector-target cell on residual3."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade14_h8_q1_dual_target_probe import read
from p06_grade12_h5_post_h13_global_target_rank import ROOT, P06, PATHS, residual_basis

H7 = P06 / 'actual-image-curvature-fourform-grade12-h7-post-h5-global-target-identity.json'
H9 = P06 / 'actual-image-curvature-fourform-grade12-h9-post-h5-necessary-reduction-independent-audit.json'
OUT = P06 / 'actual-image-curvature-fourform-grade12-h7-post-h9-full-output-countercanary.json'
SOURCES = ('q2-theta16-00010', 'q4-theta20-00010',
           'q6-theta24-00010', 'q8-theta28-00010')
SCALE = (1, 4, 16, 64)
INPUT, OUTPUT = 0, 32771


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def target_cell(source: dict[int, int], q: dict[int, int],
                left: dict[int, int]) -> tuple[int, int, list[dict]]:
    middle = {}
    hits = []
    for ann, cre, parity, coefficient in fock.terms(source.items()):
        for state, right_factor in q.items():
            if state & ann != ann or state & cre:
                continue
            destination = state ^ (ann | cre)
            factor = -coefficient if (state & parity).bit_count() & 1 else coefficient
            value = right_factor * factor
            middle[destination] = middle.get(destination, 0) + value
            if destination in left:
                hits.append({'unit_source_annihilator': ann,
                             'unit_source_creator': cre,
                             'unit_source_parity': parity,
                             'unit_source_coefficient': coefficient,
                             'right_q_state': state,
                             'right_q_coefficient': right_factor,
                             'middle_state': destination,
                             'pre_fhat_contribution': value})
    middle = {state: value for state, value in middle.items() if value}
    return sum(middle.get(state, 0) * factor for state, factor in left.items()), len(middle), hits


def main() -> None:
    assert json.loads(H7.read_text())['passed']
    assert json.loads(H9.read_text())['passed']
    data = {name: json.loads(path.read_text()) for name, path in PATHS.items()}
    names, plus = residual_basis(data, 'plus')
    _, minus = residual_basis(data, 'minus')
    assert plus[0] == minus[0]
    assert len(plus) == len(minus) == 5
    vector = plus[0]
    q = right_q.right_charge_input(INPUT)
    assert q == {32768: -1}
    states, starts, sizes, offsets, numerator = fock.load_pbw()
    left = {}
    for index, middle in enumerate(states):
        for j in range(sizes[index]):
            output_index = starts[index] + j
            if states[output_index] != OUTPUT:
                continue
            raw = numerator[offsets[index] + j]
            assert raw % 256 == 0
            factor = raw // 256 + (660 if index == output_index else 0)
            if factor:
                left[middle] = left.get(middle, 0) + factor
    assert left == {OUTPUT: 660}
    entries = []
    paths = [H7, H9, fock.PBW, *PATHS.values()]
    total = 0
    for name, scale in zip(SOURCES, SCALE):
        path = P06 / f'actual-image-curvature-fourform-grade12-h7-post-h5-{name}-unit.bin'
        unit = read(path, b'P06F14O1')
        raw, middle_support, hits = target_cell(unit, q, left)
        coefficient = vector[names.index(name)] * scale
        value = coefficient * raw
        entries.append({'name': name, 'unit_payload': str(path.relative_to(ROOT)),
                        'unit_payload_sha256': sha(path), 'unit_support': len(unit),
                        'source_coefficient_common_256_scale': coefficient,
                        'raw_fhat_t_right_q_cell': raw,
                        'weighted_cell': value,
                        'middle_support_on_input': middle_support,
                        'terms_reaching_fhat_row': hits})
        total += value
        paths.append(path)
    assert [e['weighted_cell'] for e in entries] == [
        3274077791846400, 12628585768550400,
        27782888690810880, 40130839220060160]
    assert total == 83816391471267840
    assert abs(fock.charge(OUTPUT)) == 1
    report = {
        'schema': 'p06-grade12-h7-post-h9-full-output-countercanary-v1',
        'passed': True,
        'literal_input': INPUT, 'literal_output': OUTPUT,
        'output_absolute_charge': abs(fock.charge(OUTPUT)),
        'right_q_action': [[state, value] for state, value in q.items()],
        'complete_fhat_reverse_row': [[state, value] for state, value in left.items()],
        'source_basis': 'post-h13 basis0, retained in post-h5 and post-h9 residual spaces',
        'common_source_scale': 256,
        'entries': entries,
        'full_output_target_cell': total,
        'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                         for path in sorted(set(paths))},
        'scope': ('Exact non-charge-six raw h7 Fhat·T·right-Q cell on one '
                  'post-h9 residual source vector, in both sign branches. '
                  'This disproves extension of the charge-six identity to the '
                  'full Fhat output. Ambient h6 correction may cancel it; '
                  'no selector exclusion or survival follows.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT), total)


if __name__ == '__main__':
    main()
