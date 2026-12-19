#!/usr/bin/env python3
"""Complete 393-by-496 scalar line index and first-order band support."""

import hashlib
import itertools
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
FACTOR = BASE / 'coupled_vector_320_morita_factorized_scalar_v1.json'
RADICALS = [BASE / f'coupled_vector_320_radical_highest_k{k}_v1.json'
            for k in range(17)]
HIGHEST = BASE / 'coupled_vector_320_full_factor_highest_v1.json'
PHYSICAL = BASE / 'coupled_vector_320_full_factor_physical_v1.json'
OUT = BASE / 'coupled_vector_320_full_scalar_band_index_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dominant_spinor_successors(weight):
    result = set()
    for signs in itertools.product((-1, 1), repeat=4):
        target = tuple(weight[i] + signs[i] for i in range(4))
        if target[0] >= target[1] >= target[2] >= target[3] >= 0:
            result.add(target)
    return result


def main():
    factor = json.loads(FACTOR.read_text())
    highest = json.loads(HIGHEST.read_text())
    assert factor['passed'] and highest['passed']
    assert json.loads(PHYSICAL.read_text())['passed']
    decomposition = {name: {tuple(row[:4]): row[4] for row in rows}
                     for name, rows in factor['factor_decompositions'].items()}
    source, target = [], []
    by_degree = []
    for k, path in enumerate(RADICALS):
        radial = json.loads(path.read_text())
        assert radial['passed'] and radial['radical_degree'] == k
        source_name = 'source_external_physical_even' if k % 2 == 0 else 'source_external_physical_odd'
        target_name = 'target_external_physical_odd' if k % 2 == 0 else 'target_external_physical_even'
        source_start, target_start = len(source), len(target)
        for block in radial['irreps']:
            weight = tuple(block['highest_weight'])
            for copy in range(decomposition[source_name].get(weight, 0)):
                source.append({'column': len(source), 'radical_degree': k,
                               'radical_weight_doubled': list(weight),
                               'external_physical_factor': source_name,
                               'factor_highest_copy': copy})
            for copy in range(decomposition[target_name].get(weight, 0)):
                target.append({'row': len(target), 'radical_degree': k,
                               'radical_weight_doubled': list(weight),
                               'external_physical_factor': target_name,
                               'factor_highest_copy': copy})
        expected = factor['by_radical_degree'][k]
        assert len(source) - source_start == expected['scalar_source_channels']
        assert len(target) - target_start == expected['scalar_target_channels']
        by_degree.append({'radical_degree': k,
                          'source_columns': len(source) - source_start,
                          'target_rows': len(target) - target_start,
                          'source_column_start': source_start,
                          'target_row_start': target_start})
    assert len(source) == 393 and len(target) == 496
    allowed = {'diagonal_active': [], 'raising_radical': [],
               's_linear_lowering_radical': []}
    for column in source:
        k = column['radical_degree']
        weight = tuple(column['radical_weight_doubled'])
        successors = dominant_spinor_successors(weight)
        for row in target:
            degree = row['radical_degree']
            target_weight = tuple(row['radical_weight_doubled'])
            if degree == k and target_weight == weight:
                allowed['diagonal_active'].append([row['row'], column['column']])
            elif degree == k + 1 and target_weight in successors:
                allowed['raising_radical'].append([row['row'], column['column']])
            elif degree == k - 1 and weight in dominant_spinor_successors(target_weight):
                allowed['s_linear_lowering_radical'].append([row['row'], column['column']])
    assert all(pair[0] < 496 and pair[1] < 393 for values in allowed.values() for pair in values)
    report = {
        'schema': 'coupled-vector-320-full-scalar-band-index-v1',
        'passed': True,
        'source_columns': len(source),
        'target_rows': len(target),
        'source_line_ids': source,
        'target_line_ids': target,
        'by_radical_degree': by_degree,
        'allowed_band_support': allowed,
        'allowed_entry_counts': {name: len(values) for name, values in allowed.items()},
        'band_rule': 'At the null-fibre PBW split, the active derivative preserves radical degree; its radical wedge piece raises it by one; its first s-linear Clifford contraction lowers it by one. Spin9 equivariance imposes equal irrep weights on diagonal blocks and the minuscule spinor tensor selection rule on neighboring blocks.',
        'support_is_upper_bound_not_nonzero_assertion': True,
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (FACTOR, HIGHEST, PHYSICAL, *RADICALS, Path(__file__))},
        'boundary': 'Complete scalar line labels and representation-allowed band support only. These are not integral normalized invariant vectors, certified matrix entries, maximal-minor valuations, or physical readouts.'
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'shape': [496, 393],
                      'allowed_entry_counts': report['allowed_entry_counts']}))


if __name__ == '__main__':
    main()
