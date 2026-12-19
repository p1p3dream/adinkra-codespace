#!/usr/bin/env python3
"""Audit the exact cumulative r1 system without reading physical inputs again."""
from argparse import ArgumentParser
from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from pathlib import Path

from p05_full32_cartan_85_joint_low_augmentation_audit import rank


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('old', type=Path)
    parser.add_argument('new', type=Path)
    args = parser.parse_args()
    old_bytes = args.old.read_bytes()
    new_bytes = args.new.read_bytes()
    old, new = json.loads(old_bytes), json.loads(new_bytes)
    assert len(old['rows']) == 69
    assert new['original_receipt'] == sha256(old_bytes).hexdigest()
    assert new['rows'][:69] == old['rows'] and new['column_ids'] == old['column_ids']
    ids = list(map(tuple, new['column_ids']))
    ix = {k: i for i, k in enumerate(ids)}
    assert len(ids) == len(ix) == 125 and ids[-2:] == [('pole', 0), ('pole', 1)]
    zeros = set(map(tuple, new['proved_zero_ids']))
    assert len(zeros) == 34 and zeros == {k for k in ids if k[0] not in (5, 7, 'pole')}
    matrix = []
    for i, row in enumerate(new['rows']):
        left = {tuple(k): F(v) for k, v in row['nonzero_left']}
        assert len(left) == len(row['nonzero_left']) and left.keys() <= ix.keys()
        if i >= 69:
            assert row['target_coordinate'][:2] == [5, 1]
            assert row['target_coordinate'][2:] == new['target_evaluation_sites'][i-69][1:]
            assert set(map(tuple, row['absent_by_proved_degree'])) == zeros
            assert row['evaluated_left_columns'] == 91 and not zeros & left.keys()
        matrix.append([left.get(k, F(0)) for k in ids] + [F(row['target'])])
    m, aug = rank([v[:-1] for v in matrix]), rank(matrix)
    comp = new['linear_comparison']
    assert (m, aug) == (comp['rank'], comp['augmented_rank'])
    if comp['particular'] is not None:
        v = list(map(F, comp['particular']))
        assert len(v) == 125 and all(sum(x*y for x, y in zip(v, w)) == w[-1] for w in matrix)
    kernel = []
    for sparse in comp['homogeneous_kernel_sparse']:
        v = [F(0)]*125
        for k, c in sparse:
            v[ix[tuple(k)]] = F(c)
        assert all(sum(x*y for x, y in zip(v, w)) == 0 for w in matrix)
        kernel.append(v)
    assert len(kernel) == rank(kernel) == 125-m
    if new['gate_decided']:
        left = list(map(F, new['separator']['coefficients']))
        assert len(left) == len(matrix) and m+1 == aug
        action = [sum(c*w[i] for c, w in zip(left, matrix)) for i in range(126)]
        assert not any(action[:-1]) and action[-1] and action[-1] == F(new['separator']['target'])
    assert new['saved_count7_r1'] == old['source_basis_checkpoints']['count7_r1']['sha256']
    assert new['saved_count7_r2'] == old['available_count7_r2_bank']
    source = new.get('source_basis_checkpoints', {})
    for meta in [*source.values(), *([new['fixed_stabilizer_bank']] if 'fixed_stabilizer_bank' in new else [])]:
        b = args.new.with_name(meta['file']).read_bytes()
        assert sha256(b).hexdigest() == meta['sha256']
        assert len(json.loads(gzip.decompress(b))['columns']) == 15
    print(json.dumps(dict(
        schema='p05-cartan-85-constant-r1-independent-audit-v1',
        receipt=sha256(new_bytes).hexdigest(), preserved_rows=69, rows=len(matrix),
        rank=m, augmented_rank=aug, homogeneous_directions=125-m,
        exact_separator=new['gate_decided'], source_basis_hashes_checked=len(source),
        common_substitution=comp['particular'] is not None,
        complete_r1=len(matrix) == 104, no_physical_replay=True), sort_keys=True, indent=2))


if __name__ == '__main__':
    main()
