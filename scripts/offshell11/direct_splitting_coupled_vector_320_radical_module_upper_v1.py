#!/usr/bin/env python3
"""Exact lowered radical modules and weightwise Gram inverses in upper degrees."""

import collections
import gzip
import hashlib
import itertools
import json
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_fk_degree2_84_survivor_grade4_scalar_basis_v1 as old
import direct_splitting_coupled_vector_320_source_scalar_n1_v1 as lower
import direct_splitting_coupled_vector_320_morita_source_scalar_n0_v1 as source0
import p06_curvature_fourform_grade24_radical_constraint_character as character
import p06_grade24_h3_type768_highest_gate as spinor

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
DEGREE = int(sys.argv[1])
assert 9 <= DEGREE <= 16
HIGHEST = BASE / f'coupled_vector_320_radical_highest_k{DEGREE}_v1.json'
HODGE = BASE / 'coupled_vector_320_radical_hodge_band_duality_v1.json'
OUT = BASE / f'coupled_vector_320_radical_module_k{DEGREE}_v1.json'
COMBOS = list(itertools.combinations(range(16), DEGREE))
INDEX = {x: i for i, x in enumerate(COMBOS)}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def lower_vector(vector, root):
    result = collections.defaultdict(int)
    for axes, value in vector.items():
        for pos, a in enumerate(axes):
            nxt = lower.spinor_lower(a, root)
            if nxt is None:
                continue
            moved = axes[:pos] + (nxt,) + axes[pos + 1:]
            sign = source0.sign(moved)
            if sign:
                result[tuple(sorted(moved))] += value * sign
    return {key: value for key, value in result.items() if value}


def module(highest, phase):
    seed = {tuple(axes): value for axes, value in highest['basis_support']}
    queue = collections.deque([(seed, ())])
    echelon = {}
    accepted = []
    dependent = zeros = 0
    while queue:
        vector, path = queue.popleft()
        if not vector:
            zeros += 1
            continue
        reduced = {INDEX[axes]: Fraction(value) for axes, value in vector.items()}
        for pivot, basis in sorted(echelon.items()):
            if reduced.get(pivot):
                factor = reduced[pivot]
                for column, value in basis.items():
                    reduced[column] = reduced.get(column, Fraction(0)) - factor * value
                    if not reduced[column]:
                        reduced.pop(column, None)
        if not reduced:
            dependent += 1
            continue
        pivot = min(reduced)
        factor = reduced[pivot]
        echelon[pivot] = {j: value / factor for j, value in reduced.items()}
        accepted.append((vector, path))
        for root in range(4):
            queue.append((lower_vector(vector, root), path + (root,)))
    dimension = character.dimension(tuple(highest['highest_weight']))
    assert len(accepted) == dimension
    assert dependent + zeros + dimension == 1 + 4 * dimension

    def weight(axes):
        return tuple(sum(spinor.sw(a)[i] for a in axes) for i in range(4))

    by_weight = collections.defaultdict(list)
    for i, (vector, _) in enumerate(accepted):
        weights = {weight(axes) for axes in vector}
        assert len(weights) == 1
        by_weight[next(iter(weights))].append(i)
    dual = []
    for vector, _ in accepted:
        dual.append({tuple(sorted(15 - a for a in axes)):
                     value * int(np.prod([phase[a] for a in axes]))
                     for axes, value in vector.items()})
    gram = np.zeros((dimension, dimension), dtype=np.int64)
    for i, (vector, _) in enumerate(accepted):
        for j in by_weight[tuple(-x for x in weight(next(iter(vector))))]:
            value = sum(c * dual[j].get(axes, 0)
                        for axes, c in vector.items())
            assert abs(value) < 2 ** 63
            gram[i, j] = value
    assert np.array_equal(gram, gram.T)
    gram_inv = [{} for _ in accepted]
    for weight_value, rows in by_weight.items():
        columns = by_weight[tuple(-x for x in weight_value)]
        assert len(rows) == len(columns)
        inverse = old.inverse(gram[np.ix_(columns, rows)])
        for ri, i in enumerate(rows):
            for cj, j in enumerate(columns):
                if inverse[ri][cj]:
                    gram_inv[i][j] = inverse[ri][cj]
    row_support = [[j for j in range(dimension) if gram[i, j]]
                   for i in range(dimension)]
    assert all(sum(int(gram[i, j]) * gram_inv[j].get(k, 0)
                   for j in row_support[i]) == int(i == k)
               for i in range(dimension)
               for k in (set().union(*(set(gram_inv[j])
                                      for j in row_support[i])) | {i}))
    return accepted, gram_inv, gram, dependent, zeros, by_weight


def main():
    highest = json.loads(HIGHEST.read_text())['irreps']
    assert json.loads(HODGE.read_text())['passed']
    phase, _ = spinor.phase_adapter(spinor.read_gamma())
    shards = []
    for block, high in enumerate(highest):
        accepted, gram_inv, gram, dependent, zeros, weights = module(high, phase)
        records = [{'path': list(path),
                    'support': [[list(axes), value]
                                for axes, value in sorted(vector.items())]}
                   for vector, path in accepted]
        inverse = [[[j, value.numerator, value.denominator]
                    for j, value in sorted(row.items())]
                   for row in gram_inv]
        path = BASE / f'coupled_vector_320_radical_module_k{DEGREE}_irrep{block}_v1.json.gz'
        raw = json.dumps({'schema': f'coupled-vector-320-radical-module-k{DEGREE}-shard-v1',
                          'radical_irrep_index': block,
                          'highest_weight': high['highest_weight'],
                          'accepted_lowering_vectors': records,
                          'gram_inverse_rows': inverse},
                         separators=(',', ':'), sort_keys=True).encode()
        path.write_bytes(gzip.compress(raw, mtime=0))
        shards.append({'radical_irrep_index': block,
                       'highest_weight': high['highest_weight'],
                       'dimension': len(accepted),
                       'dependent_lowering_paths': dependent,
                       'zero_lowering_paths': zeros,
                       'weight_spaces': len(weights),
                       'maximum_weight_space_dimension': max(map(len, weights.values())),
                       'gram_nonzero_cells': int(np.count_nonzero(gram)),
                       'gram_inverse_nonzero_cells': sum(map(len, gram_inv)),
                       'payload_path': str(path.relative_to(ROOT)),
                       'payload_sha256': sha(path),
                       'uncompressed_payload_sha256': hashlib.sha256(raw).hexdigest(),
                       'uncompressed_payload_bytes': len(raw)})
        print(f'irrep {block} dimension {len(accepted)} sealed', flush=True)
    assert sum(x['dimension'] for x in shards) == len(COMBOS)
    report = {
        'schema': f'coupled-vector-320-radical-module-k{DEGREE}-v1',
        'passed': True, 'radical_degree': DEGREE,
        'shards': shards,
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (HIGHEST, HODGE, Path(old.__file__),
                          Path(lower.__file__), Path(source0.__file__),
                          Path(spinor.__file__), Path(__file__))},
        'boundary': f'Exact lowered modules and weightwise Gram inverses at radical degree {DEGREE}. This supplies factorized band inputs, not the scalar operator, readout or DVR result.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'dimensions': [x['dimension'] for x in shards]}))


if __name__ == '__main__':
    main()
