#!/usr/bin/env python3
"""Invariant degree-four scalar source vectors for the surviving 84 leader."""

import collections
import gzip
import hashlib
import itertools
import json
import math
import sys
from fractions import Fraction as F
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts/offshell11'))
import direct_splitting_coupled_vector_320_source_scalar_n1_v1 as lower
import direct_splitting_coupled_vector_320_morita_source_scalar_n0_v1 as source0
import p06_grade24_h3_type768_highest_gate as spin

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
RADICAL = BASE / 'coupled_vector_320_radical_highest_k4_v1.json'
SOURCE = BASE / 'coupled_vector_320_even_factor_degree4_highest_v1.json'
PREIMAGE = BASE / 'coupled_vector_320_fk_degree2_84_survivor_grade4_preimage_v1.json'
PAYLOAD = BASE / 'coupled_vector_320_fk_degree2_84_survivor_grade4_scalar_basis_v1.json.gz'
OUT = BASE / 'coupled_vector_320_fk_degree2_84_survivor_grade4_scalar_basis_v1.json'
FOURS = list(itertools.combinations(range(16), 4))
INDEX = {t: i for i, t in enumerate(FOURS)}
EXPECTED_DIMS = [126, 44, 231, 924, 495]
EXPECTED_PATHS = [(164, 215), (27, 106), (305, 389), (1827, 946), (887, 599)]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def exterior_lower(axes, root, spinor=False):
    for pos, old in enumerate(axes):
        moved = (lower.spinor_lower(old, root), 1) if spinor else lower.vector_lower(old, root)
        if moved is None or moved[0] is None:
            continue
        nxt = axes[:pos] + (moved[0],) + axes[pos + 1:]
        sign = source0.sign(nxt)
        if sign:
            yield tuple(sorted(nxt)), sign * moved[1]


def lower_rad(v, root):
    out = collections.defaultdict(int)
    for axes, value in v.items():
        for nxt, factor in exterior_lower(axes, root, spinor=True):
            out[nxt] += value * factor
    return {key: value for key, value in out.items() if value}


def lower_src(v, root):
    out = collections.defaultdict(int)
    for (kind, axes, physical_kind, physical_axes), value in v.items():
        for nxt, factor in lower.move_axes(kind, axes, root):
            out[(kind, nxt, physical_kind, physical_axes)] += value * factor
        assert physical_kind == '84'
        for nxt, factor in exterior_lower(physical_axes, root):
            out[(kind, axes, physical_kind, nxt)] += value * factor
    return {key: value for key, value in out.items() if value}


def inverse(a):
    d = len(a)
    work = [[F(int(a[i][j])) for j in range(d)]
            + [F(int(i == j)) for j in range(d)] for i in range(d)]
    for column in range(d):
        pivot = next(i for i in range(column, d) if work[i][column])
        work[column], work[pivot] = work[pivot], work[column]
        value = work[column][column]
        work[column] = [x / value for x in work[column]]
        for row in range(d):
            if row != column and work[row][column]:
                value = work[row][column]
                work[row] = [x - value * y for x, y in zip(work[row], work[column])]
    return [row[d:] for row in work]


def module(block, highest, phase):
    seed = {tuple(t): value for t, value in highest['basis_support']}
    queue = collections.deque([(seed, ())])
    echelon = {}
    accepted = []
    dependent = zeros = 0
    while queue:
        vector, path = queue.popleft()
        if not vector:
            zeros += 1
            continue
        reduced = {INDEX[t]: F(value) for t, value in vector.items()}
        for pivot, basis in sorted(echelon.items()):
            if reduced.get(pivot):
                factor = reduced[pivot]
                for column, value in basis.items():
                    reduced[column] = reduced.get(column, F(0)) - factor * value
                    if not reduced[column]:
                        reduced.pop(column, None)
        if not reduced:
            dependent += 1
            continue
        pivot = min(reduced)
        factor = reduced[pivot]
        echelon[pivot] = {j: x / factor for j, x in reduced.items()}
        accepted.append((vector, path))
        for root in range(4):
            queue.append((lower_rad(vector, root), path + (root,)))
    assert len(accepted) == EXPECTED_DIMS[block]
    assert (dependent, zeros) == EXPECTED_PATHS[block]
    weight = lambda t: tuple(sum(spin.sw(a)[i] for a in t) for i in range(4))
    by_weight = collections.defaultdict(list)
    for i, (vector, _) in enumerate(accepted):
        by_weight[weight(next(iter(vector)))].append(i)
    # Exterior degree four has positive reversal sign.
    dual = [{tuple(sorted(15 - a for a in t)):
             int(np.prod([phase[a] for a in t])) * value
             for t, value in vector.items()} for vector, _ in accepted]
    d = len(accepted)
    gram = np.zeros((d, d), dtype=np.int64)
    for i, (vector, _) in enumerate(accepted):
        for j, functional in enumerate(dual):
            gram[i, j] = sum(value * functional.get(t, 0)
                             for t, value in vector.items())
    assert np.array_equal(gram, gram.T)
    gram_inv = [{} for _ in accepted]
    for weight_value, rows in by_weight.items():
        columns = by_weight[tuple(-x for x in weight_value)]
        assert len(rows) == len(columns)
        sub_inverse = inverse(gram[np.ix_(columns, rows)])
        for ri, i in enumerate(rows):
            for cj, j in enumerate(columns):
                if sub_inverse[ri][cj]:
                    gram_inv[i][j] = sub_inverse[ri][cj]
    row_support = [[k for k in range(d) if gram[i, k]] for i in range(d)]
    assert all(sum(int(gram[i, k]) * gram_inv[k].get(j, 0)
                   for k in row_support[i]) == int(i == j)
               for i in range(d) for j in range(d))
    return accepted, gram_inv, gram, dependent, zeros


def invariant_source(seed, accepted, gram_inv):
    sources = []
    for _, path in accepted:
        vector = seed
        for root in path:
            vector = lower_src(vector, root)
        sources.append(vector)
    scalar = collections.defaultdict(F)
    for i, source in enumerate(sources):
        for j, factor in gram_inv[i].items():
            radical = accepted[j][0]
            for source_key, source_value in source.items():
                for radical_key, radical_value in radical.items():
                    scalar[(*source_key, radical_key)] += (
                        factor * source_value * radical_value)
    scalar = {key: value for key, value in scalar.items() if value}
    denominator = math.lcm(*(value.denominator for value in scalar.values()))
    values = [int(value * denominator) for value in scalar.values()]
    common = math.gcd(*values)
    primitive = {key: int(value * denominator) // common
                 for key, value in scalar.items()}
    return primitive, denominator, common


def audit_scalar(primitive):
    bad_weight = 0
    for (kind, axes, physical_kind, physical_axes, radical), value in primitive.items():
        weight = tuple(source0.weight(axes)[i] + source0.weight(physical_axes)[i]
                       + sum(spin.sw(r)[i] for r in radical)
                       for i in range(4))
        if weight != (0, 0, 0, 0):
            bad_weight += 1
    raising = []
    for root in range(4):
        result = collections.defaultdict(int)
        for (kind, axes, physical_kind, physical_axes, radical), value in primitive.items():
            for nxt, factor in source0.external_roots(kind, axes, root):
                result[(kind, nxt, physical_kind, physical_axes, radical)] += value * factor
            for nxt, factor in source0.physical_roots(physical_kind, physical_axes, root):
                result[(kind, axes, physical_kind, nxt, radical)] += value * factor
            for pos, old in enumerate(radical):
                moved = spin.spin_raise(old, root)
                if moved is not None:
                    nxt = radical[:pos] + (moved,) + radical[pos + 1:]
                    sign = source0.sign(nxt)
                    if sign:
                        result[(kind, axes, physical_kind, physical_axes,
                                tuple(sorted(nxt)))] += value * sign
        raising.append(sum(bool(x) for x in result.values()))
    assert bad_weight == 0 and raising == [0] * 4
    return bad_weight, raising


def main():
    radical = json.loads(RADICAL.read_text())['irreps']
    source = json.loads(SOURCE.read_text())['source']
    preimage = json.loads(PREIMAGE.read_text())['channels']
    phase, _ = spin.phase_adapter(spin.read_gamma())
    blocks = []
    summary = []
    for block, channel in enumerate(preimage):
        coefficients = channel['source_highest_numerator']
        nonzero = [j for j, value in enumerate(coefficients) if value]
        if not nonzero:
            continue
        assert len(nonzero) == 1 and block in (0, 1, 3, 4)
        chosen = nonzero[0]
        seed = collections.defaultdict(int)
        for kind, axes, physical_kind, physical_axes, value in source[block]['basis'][chosen]:
            seed[(kind, tuple(axes), physical_kind, tuple(physical_axes))] += value
        seed = {key: value for key, value in seed.items() if value}
        assert all(key[0] == 'form' and key[2] == '84' for key in seed)
        accepted, gram_inv, gram, dependent, zeros = module(block, radical[block], phase)
        primitive, denominator, common = invariant_source(seed, accepted, gram_inv)
        bad_weight, raising = audit_scalar(primitive)
        records = [[kind, list(axes), physical_kind, list(physical_axes),
                    list(radical_axes), value]
                   for (kind, axes, physical_kind, physical_axes, radical_axes), value
                   in sorted(primitive.items())]
        # Contract the primitive scalar against the radical highest vector.
        ell = {tuple(sorted(15 - a for a in indices)):
               value * math.prod(phase[a] for a in indices)
               for indices, value in radical[block]['basis_support']}
        contracted = collections.defaultdict(int)
        for kind, axes, physical_kind, physical_axes, radical_axes, value in records:
            contracted[(kind, tuple(axes), physical_kind,
                        tuple(physical_axes))] += value * ell.get(tuple(radical_axes), 0)
        contracted = {key: value for key, value in contracted.items() if value}
        assert contracted == {key: denominator // common * value
                              for key, value in seed.items()}
        blocks.append({'weight_doubled': radical[block]['highest_weight'],
                       'source_highest_basis_index': chosen,
                       'primitive_coefficients': records})
        summary.append({'weight_doubled': radical[block]['highest_weight'],
                        'source_highest_basis_index': chosen,
                        'factor_preimage_coefficient_numerator': coefficients[chosen],
                        'factor_preimage_coefficient_denominator': 64,
                        'radical_module_dimension': len(accepted),
                        'dependent_lowering_paths': dependent,
                        'zero_lowering_paths': zeros,
                        'gram_nonzero_cells': int(np.count_nonzero(gram)),
                        'gram_inverse_nonzero_cells': sum(len(x) for x in gram_inv),
                        'invariant_pairing_denominator': denominator,
                        'primitive_gcd': common,
                        'scalar_support': len(records),
                        'highest_contraction_nonzero_terms': len(contracted),
                        'weight_failures': bad_weight,
                        'raising_residuals': raising})
    raw = json.dumps({'schema': 'coupled-vector-320-fk-degree2-84-survivor-grade4-scalar-basis-payload-v1',
                      'blocks': blocks}, separators=(',', ':'), sort_keys=True).encode()
    PAYLOAD.write_bytes(gzip.compress(raw, mtime=0))
    report = {
        'schema': 'coupled-vector-320-fk-degree2-84-survivor-grade4-scalar-basis-v1',
        'passed': True,
        'payload_path': str(PAYLOAD.relative_to(ROOT)),
        'payload_sha256': sha(PAYLOAD),
        'uncompressed_payload_sha256': hashlib.sha256(raw).hexdigest(),
        'blocks': summary,
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in
                         (RADICAL, SOURCE, PREIMAGE, Path(lower.__file__),
                          Path(source0.__file__), Path(spin.__file__), Path(__file__))},
        'boundary': 'Four explicit invariant degree-four scalar source vectors with exact highest contractions for the unique degree-two 84 factor survivor. Their active image and normalization are checked separately. No degree-five continuation, regular-DVR lift, or physical result follows.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'payload_sha256': sha(PAYLOAD),
                      'supports': [x['scalar_support'] for x in summary]}))


if __name__ == '__main__':
    main()
