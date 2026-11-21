#!/usr/bin/env python3
"""Primitive exact covector spanning the invariant theta5 cokernel."""

import hashlib
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
from p06_selector_n1_128_right128_total768_highest import exact_kernel
import direct_splitting_coupled_vector_320_theta6_target_matrix_v1 as matrix
import direct_splitting_coupled_vector_320_theta5_target_pivots_v1 as frame

BASE = matrix.BASE
OUT = BASE / 'coupled_vector_320_theta6_cokernel_covector_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    data = json.loads(matrix.OUT.read_text())
    target = json.loads(frame.OUT.read_text())
    assert data['passed'] and target['passed']
    columns = data['matrix_columns']
    assert len(columns) == 119 and all(len(column) == 88 for column in columns)
    equations = {}
    for j, column in enumerate(columns):
        for component in (0, 1):
            row = {i: pair[component] for i, pair in enumerate(column)
                   if pair[component]}
            if row:
                equations[j, component] = row
    rank, kernel = exact_kernel(equations, 88)
    assert rank == 87 and len(kernel) == 1
    vector = kernel[0]
    assert math.gcd(*vector) == 1
    for column in columns:
        assert sum(vector[i]*pair[0] for i, pair in enumerate(column)) == 0
        assert sum(vector[i]*pair[1] for i, pair in enumerate(column)) == 0
    terms = [{'row': i, 'coefficient': value,
              'target_label': {k: target['paired_physical_rows'][i][k]
                               for k in ('radical_degree', 'target_type',
                                         'exterior_copy', 'W320_copy', 'physical_mask')}}
             for i, value in enumerate(vector) if value]
    report = {
        'schema': 'direct-splitting-coupled-vector-320-theta6-cokernel-covector-v1',
        'passed': True,
        'target_coordinate_dimension': 88,
        'source_columns': 119,
        'exact_source_image_rank': 87,
        'primitive_cokernel_dimension': 1,
        'primitive_covector': vector,
        'nonzero_terms': terms,
        'support': len(terms),
        'maximum_absolute_coefficient': max(abs(x) for x in vector),
        'all_119_complex_source_columns_annihilated_exactly': True,
        'bindings': {str(p.relative_to(ROOT)): sha(p) for p in
                     (matrix.OUT, frame.OUT, Path(__file__))},
        'boundary': ('Explicit cokernel coordinate for this single '
                     'Spin9-invariant theta6-to-theta5 ordinary-derivative '
                     'map. It is not a gauge class, physical Fhat image, '
                     'or irreducibility witness. Its response to another '
                     'second-order defect must be computed separately.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'support': len(terms),
                      'max_coefficient': report['maximum_absolute_coefficient']}))


if __name__ == '__main__':
    main()
