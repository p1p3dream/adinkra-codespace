#!/usr/bin/env python3
"""Bind the characteristic-zero rank-87 proof for the coupled theta6 map."""

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
SAMPLE = BASE / 'coupled_vector_320_theta6_sample_kernel_v1.json'
OLD = BASE / 'coupled_vector_320_theta6_old23_global_relations_v1.json'
MIXED = BASE / 'coupled_vector_320_theta6_coupled9_global_relations_v1.json'
JOIN = BASE / 'coupled_vector_320_theta6_two_sample_join_v1.json'
CHAR = BASE / 'coupled_vector_320_theta5_target_character_v1.json'
OUT = BASE / 'coupled_vector_320_theta6_exact_rank_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    sample, old, mixed, join, character = [json.loads(p.read_text())
                                           for p in (SAMPLE, OLD, MIXED, JOIN, CHAR)]
    assert all(x['passed'] for x in (sample, old, mixed, join, character))
    assert sample['source_columns'] == join['source_columns'] == 119
    assert sample['sample_rank'] == 87
    assert sample['exact_independent_relations'] == 32
    assert all(x['joint'] == 87 for x in join['two_prime_ranks'].values())
    rows = old['relations'] + mixed['relations']
    assert sorted(x['relation_index'] for x in rows) == list(range(32))
    assert all(x['nonzero_full_target_keys'] == 0 for x in rows)
    assert all(x['conservative_exact_integer_bound'] < 2**53 for x in rows)
    assert 119 - 32 == 87
    assert join['target_invariant_capacity'] == character['invariant_target_dimension'] == 88
    report = {
        'schema': 'direct-splitting-coupled-vector-320-theta6-exact-rank-v1',
        'passed': True,
        'domain_invariant_source_dimension': 119,
        'target_invariant_dimension': 88,
        'characteristic_zero_rank': 87,
        'source_kernel_dimension': 32,
        'target_cokernel_dimension': 1,
        'rank_lower_certificate': ('Nonzero rank-87 modular minor in each '
                                   'of two independent target-row samples; '
                                   'an integer minor nonzero modulo a prime '
                                   'is nonzero over Q.'),
        'rank_upper_certificate': ('Thirty-two independent exact source '
                                   'relations, each replayed on every '
                                   'physical target coordinate with '
                                   'integer-exact arithmetic bounds.'),
        'old_only_global_relations': len(old['relations']),
        'vector_coupled_global_relations': len(mixed['relations']),
        'total_old_action_records': sum(x['action_records'] for x in old['relations'])
                                    + sum(x['old_forward_records'] for x in mixed['relations']),
        'total_vector_action_records': sum(x['vector_forward_records']
                                           for x in mixed['relations']),
        'bindings': {str(p.relative_to(ROOT)): sha(p)
                     for p in (SAMPLE, OLD, MIXED, JOIN, CHAR, Path(__file__))},
        'boundary': ('Exact rank and one-dimensional cokernel only for the '
                     'Spin9-invariant theta6-to-theta5 ordinary-derivative '
                     'map in the specified coupled four-form/vector parent '
                     'at the fixed null frame. It does not obstruct the '
                     'already solved three second-order defects, determine '
                     'higher momentum liftability, impose C_sigma/Fhat, '
                     'or prove irreducibility/off-shell closure.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'rank': 87, 'kernel': 32, 'cokernel': 1,
                      'full_action_records': report['total_old_action_records']
                                             + report['total_vector_action_records']}))


if __name__ == '__main__':
    main()
