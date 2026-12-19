#!/usr/bin/env python3
"""Join disjoint theta5 row samples for the 119-column coupled image."""

import gzip
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta6_image as rank

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
RECEIPTS = [BASE / 'coupled_vector_320_theta6_joint_rank_v1.json',
            BASE / 'coupled_vector_320_theta6_joint_rank_residue1_v1.json']
OLD_PAYLOADS = [BASE / 'theta6_selected_columns.json.gz',
                BASE / 'theta6_selected_columns_residue1_v1.json.gz']
NEW_PAYLOADS = [BASE / 'coupled_vector_320_theta6_selected_columns_v1.json.gz',
                BASE / 'coupled_vector_320_theta6_selected_columns_residue1_v1.json.gz']
OUT = BASE / 'coupled_vector_320_theta6_two_sample_join_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def columns(path):
    with gzip.open(path, 'rt') as handle:
        data = json.load(handle)
    return [{(a, alpha, mask): (re, im)
             for a, alpha, mask, re, im in rows}
            for rows in data['columns']]


def main():
    assert not OUT.exists()
    receipts = [json.loads(path.read_text()) for path in RECEIPTS]
    assert all(x['passed'] for x in receipts)
    assert receipts[0]['vector_column_labels'] == receipts[1]['vector_column_labels']
    old = [columns(path) for path in OLD_PAYLOADS]
    new = [columns(path) for path in NEW_PAYLOADS]
    assert all(len(x) == 105 for x in old)
    assert all(len(x) == 14 for x in new)
    for left, right in zip(old[0]+new[0], old[1]+new[1]):
        assert not set(left).intersection(right)
    joint = [{**left, **right}
             for left, right in zip(old[0]+new[0], old[1]+new[1])]
    ranks = {}
    for prime in (65521, 65537):
        old_rank = rank.rank_with_pivots(joint[:105], prime)[0]
        vector_rank = rank.rank_with_pivots(joint[105:], prime)[0]
        total, pivots, chosen = rank.rank_with_pivots(joint, prime)
        assert total <= 88
        ranks[str(prime)] = {'old': old_rank, 'vector': vector_rank,
                             'joint': total, 'minor_columns': chosen,
                             'minor_row_count': len(pivots)}
    report = {
        'schema': 'direct-splitting-coupled-vector-320-theta6-two-sample-join-v1',
        'passed': True,
        'target_invariant_capacity': 88,
        'disjoint_sample_residues_modulo_32': [0, 1],
        'source_columns': 119,
        'two_prime_ranks': ranks,
        'characteristic_zero_conclusion': ('Full invariant target is attained'
                                           if all(x['joint'] == 88 for x in ranks.values())
                                           else 'Only a rank lower bound; full row completeness is open'),
        'bindings': {str(p.relative_to(ROOT)): sha(p)
                     for p in (*RECEIPTS, *OLD_PAYLOADS, *NEW_PAYLOADS,
                               Path(__file__))},
        'boundary': ('If rank remains 87, two samples still do not certify '
                     'an all-row cokernel. A nonzero rank-88 minor would '
                     'certify surjectivity by the exact character upper bound.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'ranks': {p: row['joint'] for p, row in ranks.items()},
                      'conclusion': report['characteristic_zero_conclusion']}))


if __name__ == '__main__':
    main()
