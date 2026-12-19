#!/usr/bin/env python3
"""Exact 32-relation candidate kernel of the two-sample theta6 joint map."""

import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_theta6_two_sample_join_v1 as joined
import direct_splitting_fourform330_d1_320_theta6_image as rank
from p06_selector_n1_128_right128_total768_highest import exact_kernel

BASE = joined.BASE
OUT = BASE / 'coupled_vector_320_theta6_sample_kernel_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    join = json.loads(joined.OUT.read_text())
    assert join['passed'] and all(x['joint'] == 87
                                  for x in join['two_prime_ranks'].values())
    first = joined.columns(joined.OLD_PAYLOADS[0]) + joined.columns(joined.NEW_PAYLOADS[0])
    second = joined.columns(joined.OLD_PAYLOADS[1]) + joined.columns(joined.NEW_PAYLOADS[1])
    columns = [{**left, **right} for left, right in zip(first, second)]
    assert len(columns) == 119
    modular_rank, pivots, selected = rank.rank_with_pivots(columns, 65521)
    assert modular_rank == len(pivots) == len(selected) == 87
    rows = {
        row: {column: columns[column].get(row[0], (0, 0))[row[1]]
              for column in range(119)
              if columns[column].get(row[0], (0, 0))[row[1]]}
        for row in pivots
    }
    exact_rank, kernel = exact_kernel(rows, 119)
    assert exact_rank == 87 and len(kernel) == 32
    relations = []
    max_coefficient = 0
    for vector in kernel:
        terms = [[j, value] for j, value in enumerate(vector) if value]
        residual = {}
        for j, coefficient in terms:
            for key, pair in columns[j].items():
                prior = residual.get(key, (0, 0))
                value = (prior[0] + coefficient * pair[0],
                         prior[1] + coefficient * pair[1])
                if value == (0, 0):
                    residual.pop(key, None)
                else:
                    residual[key] = value
        assert not residual
        relations.append(terms)
        max_coefficient = max(max_coefficient,
                              *(abs(value) for _, value in terms))
    report = {
        'schema': 'direct-splitting-coupled-vector-320-theta6-sample-kernel-v1',
        'passed': True,
        'source_columns': 119,
        'sample_rank': 87,
        'exact_independent_relations': 32,
        'pivot_rows': 87,
        'relations': relations,
        'relation_supports': [len(x) for x in relations],
        'maximum_absolute_relation_coefficient': max_coefficient,
        'all_two_sample_real_imaginary_rows_zero': True,
        'bindings': {str(p.relative_to(ROOT)): sha(p) for p in
                     (joined.OUT, *joined.OLD_PAYLOADS,
                      *joined.NEW_PAYLOADS, Path(__file__))},
        'boundary': ('These 32 relations vanish on two disjoint one-in-32 '
                     'target samples only. Full physical target replay or '
                     'an invariant-row completeness proof is required '
                     'before rank 87 becomes a global upper bound.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'relations': len(relations),
                      'support_range': [min(map(len, relations)),
                                        max(map(len, relations))],
                      'max_coefficient': max_coefficient}))


if __name__ == '__main__':
    main()
