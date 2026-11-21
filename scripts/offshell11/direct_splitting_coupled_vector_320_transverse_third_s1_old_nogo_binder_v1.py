#!/usr/bin/env python3
"""Bind the exact old-only s^1 third-coefficient obstruction."""

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
INVENTORY = BASE/'coupled_vector_320_transverse_third_s12_reduced_inventory_v1.json'
SUPPORT = BASE/'coupled_vector_320_transverse_third_s1_structural_support_v1.json'
RELATION = BASE/'coupled_vector_320_transverse_third_s1_exact_row_obstruction_v1.json'
DEFECT = BASE/'coupled_vector_320_transverse_third_s1_defect_v1.json'
OUT = BASE/'coupled_vector_320_transverse_third_s1_old_nogo_binder_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    inventory, support, relation, defect = [json.loads(path.read_text())
                                            for path in (INVENTORY, SUPPORT, RELATION, DEFECT)]
    assert all(item['passed'] for item in (inventory, support, relation, defect))
    row = inventory['results']['s^1']
    assert row['naive_source_channels'] == 227
    assert row['operator_eligible_source_channels'] == 111
    assert row['reduction'] == 116
    assert relation['old_source_columns_annihilated_exactly'] == 111
    assert relation['defect_response'] != 0
    assert support['residual_rows'] == defect['selected_nonzero_target_keys'] == 98858
    # The source derivative can preserve or lower radical grade by one.
    assert set(map(int, support['possible_residual_coordinates'])) == {1, 2, 3, 4, 5}
    report = {
        'schema': 'direct-splitting-coupled-vector-320-transverse-third-s1-old-nogo-binder-v1',
        'passed': True,
        'fixed_lower_order_source': 'displayed coupled scalar-positive source and fixed polynomial transverse second correction',
        'coefficient': 't^3 s^1',
        'old_theta8_source_channels': 227,
        'structurally_zero_on_certificate_rows': row['reduction'],
        'remaining_channels_annihilated_exactly': row['operator_eligible_source_channels'],
        'primitive_relation_terms': len(relation['primitive_integer_row_relation_terms']),
        'nonzero_defect_response': relation['defect_response'],
        'bindings': {str(p.relative_to(ROOT)): sha(p)
                     for p in (INVENTORY, SUPPORT, RELATION, DEFECT, Path(__file__))},
        'conclusion': ('No old four-form theta8 correction can cancel this '
                       'fixed s-linear third-order defect, already on the '
                       'primitive exact selected real-coordinate relation.'),
        'boundary': ('This is not a no-go for the coupled parent. Vector '
                     'theta8 corrections, changes to lower-order homogeneous '
                     'choices, other source heads, source constraints and '
                     'physical quotient remain untested.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'old_channels': 227, 'relation_terms': report['primitive_relation_terms']}))


if __name__ == '__main__':
    main()
