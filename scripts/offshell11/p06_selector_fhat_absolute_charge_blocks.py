#!/usr/bin/env python3
"""Exact absolute-charge block decomposition of the archived Fhat matrix."""
from __future__ import annotations

import hashlib
import json
from collections import Counter
from pathlib import Path

import p06_grade24_h3_f1_probe as fock

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
CHARGE_SIX = P06 / 'actual-image-curvature-fourform-selector-charge6-fhat-projector-independent-audit.json'
OUT = P06 / 'actual-image-curvature-fourform-selector-fhat-absolute-charge-blocks.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    states, starts, sizes, offsets, numerator = fock.load_pbw()
    assert len(states) == 65536
    charges = [abs(fock.charge(state)) for state in states]
    dimensions = Counter(charges)
    edges = Counter()
    cross = []
    incoming_32771 = []
    outgoing_32771 = []
    total = 0
    for index, middle in enumerate(states):
        for j in range(sizes[index]):
            target_index = starts[index] + j
            output = states[target_index]
            raw = numerator[offsets[index] + j]
            assert raw % 256 == 0
            value = raw // 256 + (660 if index == target_index else 0)
            if not value:
                continue
            total += 1
            a, b = charges[index], charges[target_index]
            edges[a] += 1
            if a != b:
                cross.append((middle, output, value))
            if output == 32771:
                incoming_32771.append((middle, value))
            if middle == 32771:
                outgoing_32771.append((output, value))
    assert total == 801478
    assert not cross
    assert sum(dimensions.values()) == 65536
    assert incoming_32771 == outgoing_32771 == [(32771, 660)]
    assert charges[states.index(32771)] == 1
    assert json.loads(CHARGE_SIX.read_text())['passed']
    report = {
        'schema': 'p06-selector-fhat-absolute-charge-blocks-v1',
        'passed': True,
        'basis_dimension': 65536,
        'nonzero_fhat_edges_checked': total,
        'absolute_charge_block_dimensions': {str(k): dimensions[k] for k in sorted(dimensions)},
        'nonzero_edges_by_absolute_charge': {str(k): edges[k] for k in sorted(edges)},
        'cross_absolute_charge_nonzero_edges': len(cross),
        'state_32771_absolute_charge': 1,
        'state_32771_complete_incoming_row': incoming_32771,
        'state_32771_complete_outgoing_row': outgoing_32771,
        'global_1320_projector_counterexample': 'Fhat(32771)=660*32771, so Fhat^2(32771)=660*Fhat(32771), not 1320*Fhat(32771)',
        'input_sha256': {str(fock.PBW.relative_to(ROOT)): sha(fock.PBW),
                         str(CHARGE_SIX.relative_to(ROOT)): sha(CHARGE_SIX)},
        'scope': ('Exact archived PBW Fhat block decomposition by absolute '
                  'unit-Fock charge. This does not establish any other block '
                  'rank or a full-output selector target identity.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT), total)


if __name__ == '__main__':
    main()
