#!/usr/bin/env python3
"""Exact abstract 38-channel regular-G4 grade10 Hom and height inventory."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter
from pathlib import Path

from p06_psi_q2_hom_inventory import VECTOR, add, decompose, sym_weights, tensor
from p06_curvature_fourform_grade26_hom_independent import fixture

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
KOSZUL = P06 / 'actual-image-curvature-fourform-koszul-finite-presentation.json'
OUT = P06 / 'actual-image-curvature-fourform-grade10-regular-hom-inventory.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def height_lower_bound(q: int, s_power: int) -> int:
    theta = 10 + 2 * q
    d = 32 - theta
    offset = q - 1 - d // 2
    n_min = max(0, -offset)
    if (n_min + offset) % 2:
        n_min += 1
    return 2 * n_min + offset + 2 * s_power


def main() -> None:
    koszul = json.loads(KOSZUL.read_text())
    assert koszul['passed']
    source = {}
    for k in range(4):
        form = Counter(add(*(VECTOR[i] for i in subset))
                       for subset in itertools.combinations(range(11), k))
        source[k] = {}
        for m in range(10):
            harmonic = sym_weights(m) - sym_weights(m - 2) if m >= 2 else sym_weights(m)
            source[k][m] = decompose(tensor(harmonic, form))
    rows = []
    for q in range(1, 11):
        theta = 10 + 2 * q
        target = fixture(max(theta, 32 - theta))
        for s_power in range(q // 2 + 1):
            primitive = q - 2 * s_power
            multiplicities = Counter()
            for k, sign, m in ((3, 1, primitive - 1),
                               (2, -1, primitive - 2),
                               (1, 1, primitive - 3),
                               (0, -1, primitive - 4)):
                if m >= 0:
                    multiplicities.update({label: sign * count
                                           for label, count in source[k][m].items()})
            assert all(count >= 0 for count in multiplicities.values())
            for label, count in sorted(multiplicities.items()):
                target_count = target.get(label, 0)
                if count and target_count:
                    rows.append({
                        'theta': theta, 'momentum_degree': q,
                        's_power': s_power, 'primitive_momentum_degree': primitive,
                        'irrep': label, 'source_multiplicity': count,
                        'target_multiplicity': target_count,
                        'hom_multiplicity': count * target_count,
                        'first_height_lower_bound': height_lower_bound(q, s_power),
                    })
    assert sum(row['hom_multiplicity'] for row in rows) == 38
    by_q = {str(q): sum(row['hom_multiplicity'] for row in rows
                         if row['momentum_degree'] == q)
            for q in range(1, 11)}
    assert by_q == {str(i + 1): n for i, n in enumerate((1, 3, 6, 9, 6, 6, 3, 2, 1, 1))}
    h0 = [row for row in rows if row['first_height_lower_bound'] == 0]
    assert len(h0) == 1 and h0[0]['hom_multiplicity'] == 1
    assert (h0[0]['theta'], h0[0]['momentum_degree'], h0[0]['irrep'], h0[0]['s_power']) == (22, 6, '40010', 0)
    report = {
        'schema': 'p06-grade10-regular-hom-inventory-v1',
        'passed': True,
        'source_dimension': 38,
        'complete_irrep_rows': rows,
        'multiplicity_by_momentum_degree': by_q,
        'unique_possible_h0_channel': h0[0],
        'height_formula': ('For grade10 theta=10+2q and formal d=32-theta, '
                           'ord_s=(q-1+N-d/2)/2 and h=N+2ord_s. The listed '
                           'lower bound includes 2 times explicit s dressing.'),
        'input_sha256': {str(KOSZUL.relative_to(ROOT)): sha(KOSZUL)},
        'scope': ('Complete abstract Spin11 Hom count and generic height lower '
                  'bounds for the homogeneous grade10 regular-G4 source family. '
                  'Only the unique possible h0 channel has a typed payload so '
                  'far; C_sigma, Fhat and the other 37 Clebsch channels remain open.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT), len(rows), h0[0])


if __name__ == '__main__':
    main()
