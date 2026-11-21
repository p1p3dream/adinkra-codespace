#!/usr/bin/env python3
"""Exact B5 irrep inventory for all 29 grade12 regular-G4 source channels."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter
from pathlib import Path

from p06_psi_q2_hom_inventory import SOURCE, VECTOR, add, decompose, sym_weights, tensor
from p06_curvature_fourform_grade26_hom_independent import fixture

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
KOSZUL = P06 / 'actual-image-curvature-fourform-koszul-finite-presentation.json'
GEOMETRIC = P06 / 'actual-image-curvature-fourform-grade12-geometric-manifest.json'
OUT = P06 / 'actual-image-curvature-fourform-grade12-regular-hom-inventory.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    koszul = json.loads(KOSZUL.read_text())
    geometric = json.loads(GEOMETRIC.read_text())
    assert koszul['passed'] and geometric['passed']
    source = {}
    for k in range(4):
        form = Counter(add(*(VECTOR[i] for i in subset))
                       for subset in itertools.combinations(range(11), k))
        source[k] = {}
        for m in range(9):
            harmonic = sym_weights(m)-sym_weights(m-2) if m >= 2 else sym_weights(m)
            source[k][m] = decompose(tensor(harmonic, form))
    rows = []
    for q in range(1, 10):
        theta = 12+2*q
        target = fixture(max(theta, 32-theta))
        for s_power in range(q//2+1):
            primitive_degree = q-2*s_power
            multiplicities = Counter()
            for k, sign, m in ((3, 1, primitive_degree-1),
                               (2, -1, primitive_degree-2),
                               (1, 1, primitive_degree-3),
                               (0, -1, primitive_degree-4)):
                if m >= 0:
                    multiplicities.update({label: sign*count for label,count in source[k][m].items()})
            assert all(count >= 0 for count in multiplicities.values())
            for label,count in sorted(multiplicities.items()):
                target_count = target.get(label,0)
                if not count or not target_count:
                    continue
                rows.append({'theta': theta, 'momentum_degree': q,
                             's_power': s_power, 'primitive_momentum_degree': primitive_degree,
                             'irrep': label, 'source_multiplicity': count,
                             'target_multiplicity': target_count,
                             'hom_multiplicity': count*target_count})
    assert sum(row['hom_multiplicity'] for row in rows) == 29
    by_q = {str(q): sum(row['hom_multiplicity'] for row in rows if row['momentum_degree']==q)
            for q in range(1,10)}
    assert by_q == {'1':2,'2':3,'3':6,'4':5,'5':6,'6':3,'7':2,'8':1,'9':1}
    geometric_names = {entry['name'] for entry in geometric['geometric_calibration_columns']}
    for entry in geometric['geometric_calibration_columns']:
        assert any(row['theta']==entry['theta_degree'] and row['momentum_degree']==entry['momentum_degree']
                   and row['irrep']==entry['irrep'] and row['s_power']==entry['s_power']
                   for row in rows)
    receipt = {'schema': 'p06-grade12-regular-hom-inventory-v1', 'passed': True,
               'source_dimension': 29, 'geometric_calibration_channels': len(geometric_names),
               'nongeometric_channels': 20,
               'complete_irrep_rows': rows, 'multiplicity_by_momentum_degree': by_q,
               'character_formula': 'At primitive q, D4 irreps are E3(H^(q-1) tensor Lambda3) minus E2(H^(q-2) tensor Lambda2) plus E1(H^(q-3) tensor Lambda1) minus E0(H^(q-4)), then paired with theta-level target irreps. At fixed grade12, q differs from primitive degree by 2s.',
               'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                                for path in (SOURCE, KOSZUL, GEOMETRIC)},
               'scope': 'Complete abstract Spin11 Hom and regular-source multiplicity inventory at grade12. Exact nongeometric Clebsch payloads, source constraints, image and null selector remain open.'}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
