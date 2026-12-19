#!/usr/bin/env python3
"""Read-only exact audit of the constant r0 checkpoint and 43-direction carry."""
from argparse import ArgumentParser
from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from pathlib import Path

from p05_full32_cartan_85_joint_low_augmentation_audit import rank


def dot(v, w):
    return sum(x*y for x, y in zip(v, w))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('old', type=Path)
    parser.add_argument('new', type=Path)
    args = parser.parse_args()
    old_bytes, new_bytes = args.old.read_bytes(), args.new.read_bytes()
    old, new = json.loads(old_bytes), json.loads(new_bytes)
    assert len(old['rows']) == 104
    assert new['original_receipt'] == sha256(old_bytes).hexdigest()
    assert new['rows'][:104] == old['rows'] and new['column_ids'] == old['column_ids']
    ids = list(map(tuple, new['column_ids']))
    ix = {k: i for i, k in enumerate(ids)}
    assert len(ids) == len(ix) == 125 and ids[-2:] == [('pole', 0), ('pole', 1)]
    zero = set(map(tuple, new['proved_zero_ids']))
    assert len(zero) == 34 and zero == {k for k in ids if k[0] not in (5, 7, 'pole')}
    if 'target_evaluation_matrix' in new:
        ev = [list(map(F, row)) for row in new['target_evaluation_matrix']]
        assert len(ev) == 16 and all(len(row) == 16 for row in ev)
        assert rank(ev) == 16
    matrix = []
    for i, row in enumerate(new['rows']):
        left = {tuple(k): F(v) for k, v in row['nonzero_left']}
        assert len(left) == len(row['nonzero_left']) and left.keys() <= ix.keys()
        if i >= 104:
            assert row['target_coordinate'][:2] == [5, 0]
            assert row['target_coordinate'][1:] == new['target_evaluation_sites'][i-104]
            assert set(map(tuple, row['absent_by_proved_degree'])) == zero
            assert row['evaluated_left_columns'] == 91 and not zero & left.keys()
        matrix.append([left.get(k, F(0)) for k in ids] + [F(row['target'])])

    def kernel(comp, rows, dimension):
        span = []
        for sparse in comp['homogeneous_kernel_sparse']:
            v = [F(0)]*125
            for k, c in sparse:
                v[ix[tuple(k)]] = F(c)
            assert all(dot(v, w) == 0 for w in rows)
            span.append(v)
        assert len(span) == rank(span) == dimension
        return span

    prior = old['linear_comparison']
    carry = list(map(F, prior['particular']))
    assert len(carry) == 125
    assert all(dot(carry, w) == w[-1] for w in matrix[:104])
    span = kernel(prior, matrix[:104], 43)
    quotient = [[dot(v, w) for v in span] + [w[-1]-dot(carry, w)] for w in matrix[104:]]
    q = rank([row[:-1] for row in quotient]) if quotient else 0
    qa = rank(quotient) if quotient else 0
    m, a = rank([v[:-1] for v in matrix]), rank(matrix)
    comp = new['linear_comparison']
    assert (m, a) == (comp['rank'], comp['augmented_rank']) == (82+q, 82+qa)
    if comp['particular'] is not None:
        v = list(map(F, comp['particular']))
        assert len(v) == 125 and all(dot(v, w) == w[-1] for w in matrix)
    else:
        assert new['gate_decided']
    kernel(comp, matrix, 125-m)
    separator_target = None
    separator_support = 0
    prior_new_pair = None
    if new['gate_decided']:
        f = list(map(F, new['separator']['coefficients']))
        assert len(f) == len(matrix) and a == m+1
        action = [dot(f, [s[j] for s in matrix]) for j in range(126)]
        assert not any(action[:-1]) and action[-1] and action[-1] == F(new['separator']['target'])
        separator_target = str(action[-1])
        separator_support = sum(bool(x) for x in f)
        prior_new_pair = [rank([row[:-1] for row in quotient[:-1]]), rank(quotient[:-1])] if len(quotient) > 1 else [0, 0]
        assert prior_new_pair[0] == prior_new_pair[1] and f[-1]
    expected = {'count7_r0': old['source_basis_checkpoints']['count7_r0']['sha256'],
                'count7_r1': old['saved_count7_r1'], 'count7_r2': old['saved_count7_r2']}
    for i, (key, mdata) in enumerate(sorted(new['source_basis_checkpoints'].items())):
        b = args.new.with_name(mdata['file']).read_bytes()
        assert sha256(b).hexdigest() == mdata['sha256'] == expected[key]
        assert len(json.loads(gzip.decompress(b))['columns']) == (15, 28, 12)[i]
    print(json.dumps(dict(
        schema='p05-cartan-85-constant-r0-independent-audit-v1',
        receipt=sha256(new_bytes).hexdigest(), preserved_rows=104, rows=len(matrix),
        rank=m, augmented_rank=a, homogeneous_directions=125-m,
        prior_homogeneous_directions_checked=43, added_rank_on_the_carry=q,
        added_augmented_rank_on_the_carry=qa, exact_separator=new['gate_decided'],
        common_substitution=comp['particular'] is not None,
        separator_target=separator_target, separator_support=separator_support,
        projected_ranks_before_last_row=prior_new_pair,
        complete_r0=len(matrix) == 120, no_physical_replay=True), sort_keys=True, indent=2))


if __name__ == '__main__':
    main()
