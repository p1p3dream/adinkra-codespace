#!/usr/bin/env python3
"""Invariant degree-three scalar correction vectors for both surviving 84 leaders."""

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
RADICAL = BASE / 'coupled_vector_320_radical_highest_k3_v1.json'
SOURCE = BASE / 'coupled_vector_320_odd_factor_degree3_highest_v1.json'
PREIMAGE = BASE / 'coupled_vector_320_fk_degree2_84_preimage_v1.json'
PAYLOAD = BASE / 'coupled_vector_320_fk_degree2_84_scalar_first_correction_basis_v1.json.gz'
OUT = BASE / 'coupled_vector_320_fk_degree2_84_scalar_first_correction_basis_v1.json'
TRIPLES = list(itertools.combinations(range(16), 3))
TRIPLE_INDEX = {t: i for i, t in enumerate(TRIPLES)}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def lower_rad(v, root):
    out = collections.defaultdict(int)
    for axes, value in v.items():
        for pos, old in enumerate(axes):
            moved = lower.spinor_lower(old, root)
            if moved is None:
                continue
            nxt = axes[:pos] + (moved,) + axes[pos + 1:]
            sign = source0.sign(nxt)
            if sign:
                out[tuple(sorted(nxt))] += value * sign
    return {key: value for key, value in out.items() if value}


def lower_src(v, root):
    out = collections.defaultdict(int)
    for (kind, axes, vector, spinor), value in v.items():
        for nxt, factor in lower.move_axes(kind, axes, root):
            out[(kind, nxt, vector, spinor)] += value * factor
        moved = lower.vector_lower(vector, root)
        if moved is not None:
            out[(kind, axes, moved[0], spinor)] += value * moved[1]
        moved = lower.spinor_lower(spinor, root)
        if moved is not None:
            out[(kind, axes, vector, moved)] += value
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


def radical_module(block, highest, phase):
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
        reduced = {TRIPLE_INDEX[t]: F(value) for t, value in vector.items()}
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
    assert len(accepted) == (128 if block == 0 else 432)
    assert (dependent, zeros) == ((137, 248) if block == 0 else (716, 581))
    weight = lambda t: tuple(sum(spin.sw(a)[i] for a in t) for i in range(4))
    by_weight = collections.defaultdict(list)
    for i, (vector, _) in enumerate(accepted):
        by_weight[weight(next(iter(vector)))].append(i)
    dual = [{tuple(sorted(15 - a for a in t)):
             -int(np.prod([phase[a] for a in t])) * value
             for t, value in vector.items()} for vector, _ in accepted]
    d = len(accepted)
    gram = np.zeros((d, d), dtype=np.int64)
    for i, (vector, _) in enumerate(accepted):
        for j, functional in enumerate(dual):
            gram[i, j] = sum(value * functional.get(t, 0)
                             for t, value in vector.items())
    assert np.array_equal(gram, gram.T)
    assert np.count_nonzero(gram) == (236 if block == 0 else 1624)
    gram_inv = [{} for _ in accepted]
    for weight_value, rows in by_weight.items():
        columns = by_weight[tuple(-x for x in weight_value)]
        assert len(rows) == len(columns)
        sub_inverse = inverse(gram[np.ix_(columns, rows)])
        for ri, i in enumerate(rows):
            for cj, j in enumerate(columns):
                if sub_inverse[ri][cj]:
                    gram_inv[i][j] = sub_inverse[ri][cj]
    assert all(sum(int(gram[i, k]) * gram_inv[k].get(j, 0)
                   for k in range(d) if gram[i, k]) == int(i == j)
               for i in range(d) for j in range(d))
    return accepted, gram_inv, gram, dependent, zeros


def invariant_source(seed, module, gram_inv):
    sources = []
    for _, path in module:
        vector = seed
        for root in path:
            vector = lower_src(vector, root)
        sources.append(vector)
    scalar = collections.defaultdict(F)
    for i, source in enumerate(sources):
        for j, factor in gram_inv[i].items():
            radical = module[j][0]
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
    for (kind, axes, vector, spinor, radical), value in primitive.items():
        weight = tuple(source0.weight(axes)[i] + spin.vw(vector)[i]
                       + spin.sw(spinor)[i]
                       + sum(spin.sw(r)[i] for r in radical)
                       for i in range(4))
        if weight != (0, 0, 0, 0):
            bad_weight += 1
    raising = []
    for root in range(4):
        result = collections.defaultdict(int)
        for (kind, axes, vector, spinor, radical), value in primitive.items():
            for nxt, factor in source0.external_roots(kind, axes, root):
                result[(kind, nxt, vector, spinor, radical)] += value * factor
            moved = spin.vector_raise(vector, root)
            if moved:
                result[(kind, axes, moved[0], spinor, radical)] += value * moved[1]
            moved = spin.spin_raise(spinor, root)
            if moved is not None:
                result[(kind, axes, vector, moved, radical)] += value
            for pos, old in enumerate(radical):
                moved = spin.spin_raise(old, root)
                if moved is not None:
                    nxt = radical[:pos] + (moved,) + radical[pos + 1:]
                    sign = source0.sign(nxt)
                    if sign:
                        result[(kind, axes, vector, spinor,
                                tuple(sorted(nxt)))] += value * sign
        raising.append(sum(bool(x) for x in result.values()))
    assert bad_weight == 0 and raising == [0] * 4
    return bad_weight, raising


def main():
    highest_rad = json.loads(RADICAL.read_text())['irreps']
    highest_src = json.loads(SOURCE.read_text())['source']
    preimage = json.loads(PREIMAGE.read_text())['cases']
    phase, _ = spin.phase_adapter(spin.read_gamma())
    modules = [radical_module(i, highest_rad[i], phase) for i in range(2)]
    payload = []
    summary = []
    for case in preimage:
        case_blocks = []
        case_summary = []
        for block, channel in enumerate(case['channels']):
            coefficients = channel['source_highest_numerator']
            assert len(coefficients) == len(highest_src[block]['basis'])
            seed = collections.defaultdict(int)
            for coefficient, line in zip(coefficients, highest_src[block]['basis']):
                for kind, axes, vector, spinor, value in line:
                    seed[(kind, tuple(axes), vector, spinor)] += coefficient * value
            seed = {key: value for key, value in seed.items() if value}
            module, gram_inv, gram, dependent, zeros = modules[block]
            primitive, denominator, common = invariant_source(seed, module, gram_inv)
            bad_weight, raising = audit_scalar(primitive)
            records = [[kind, list(axes), vector, spinor, list(radical), value]
                       for (kind, axes, vector, spinor, radical), value
                       in sorted(primitive.items())]
            case_blocks.append({'weight_doubled': highest_rad[block]['highest_weight'],
                                'primitive_coefficients': records})
            case_summary.append({'weight_doubled': highest_rad[block]['highest_weight'],
                                 'radical_module_dimension': len(module),
                                 'dependent_lowering_paths': dependent,
                                 'zero_lowering_paths': zeros,
                                 'gram_nonzero_cells': int(np.count_nonzero(gram)),
                                 'gram_inverse_nonzero_cells': sum(len(x) for x in gram_inv),
                                 'invariant_pairing_denominator': denominator,
                                 'primitive_gcd': common,
                                 'scalar_support': len(records),
                                 'weight_failures': bad_weight,
                                 'raising_residuals': raising})
        payload.append({'leading_case': case['leading_case'], 'blocks': case_blocks})
        summary.append({'leading_case': case['leading_case'], 'blocks': case_summary})
    raw = json.dumps({'schema': 'coupled-vector-320-fk-degree2-84-scalar-first-correction-basis-payload-v1',
                      'cases': payload}, separators=(',', ':'), sort_keys=True).encode()
    PAYLOAD.write_bytes(gzip.compress(raw, mtime=0))
    report = {
        'schema': 'coupled-vector-320-fk-degree2-84-scalar-first-correction-basis-v1',
        'passed': True,
        'payload_path': str(PAYLOAD.relative_to(ROOT)),
        'payload_sha256': sha(PAYLOAD),
        'uncompressed_payload_sha256': hashlib.sha256(raw).hexdigest(),
        'uncompressed_payload_bytes': len(raw),
        'cases': summary,
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in
                         (RADICAL, SOURCE, PREIMAGE, Path(lower.__file__),
                          Path(source0.__file__), Path(spin.__file__), Path(__file__))},
        'boundary': 'Four explicit invariant degree-three scalar source vectors for the two 84 leading cases, with complete radical module Gram inversion and zero Spin9 raising residuals. Their active images and full first-lift cancellation are separate tests. No DVR or physical conclusion follows.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'payload_sha256': sha(PAYLOAD),
                      'supports': [[x['scalar_support'] for x in case['blocks']]
                                   for case in summary]}))


if __name__ == '__main__':
    main()
