#!/usr/bin/env python3
"""Exact coevaluation of all degree-two hook429 factor-highest lines."""

import hashlib
import itertools
import json
import math
from collections import defaultdict, deque
from fractions import Fraction
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_source_scalar_n1_v1 as lower
import direct_splitting_coupled_vector_320_morita_source_scalar_n0_v1 as source0
import direct_splitting_coupled_vector_320_transverse_form_frame_join_v1 as bridge
import p06_grade24_h3_type768_highest_gate as spin
from certify_hook429_k1_spinor_highest_v1 import metric2, permutation_sign
from certify_hook429_k2_even_highest_v1 import trace44


ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
HIGHEST = BASE / 'hook429_k2_even_highest_v1.json'
RADICAL = OLD / 'coupled_vector_320_radical_highest_k2_v1.json'
FRAME = OLD / 'coupled_vector_320_transverse_form_frame_join_v1.json'
OUT = BASE / 'hook429_k2_scalar_basis_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def exterior_lower(axes, root, spinor=False):
    for position, old in enumerate(axes):
        moved = ((lower.spinor_lower(old, root), 1) if spinor else
                 lower.vector_lower(old, root))
        if moved is None or moved[0] is None:
            continue
        new = axes[:position] + (moved[0],) + axes[position + 1:]
        sign = source0.sign(new)
        if sign:
            yield tuple(sorted(new)), sign * moved[1]


def symmetric_lower(axes, root):
    for position, old in enumerate(axes):
        moved = lower.vector_lower(old, root)
        if moved is not None:
            new = axes[:position] + (moved[0],) + axes[position + 1:]
            yield tuple(sorted(new)), moved[1]


def step_natural(vector, root):
    out = defaultdict(int)
    for axes, value in vector.items():
        for new, factor in exterior_lower(axes, root):
            out[new] += value * factor
    return {key: value for key, value in out.items() if value}


def step_radical(vector, root):
    out = defaultdict(int)
    for axes, value in vector.items():
        for new, factor in exterior_lower(axes, root, spinor=True):
            out[new] += value * factor
    return {key: value for key, value in out.items() if value}


def step_source(vector, root):
    out = defaultdict(int)
    for (h, b, c, kind, axes), value in vector.items():
        moved = lower.vector_lower(h, root) if h < 9 else None
        if moved is not None:
            out[(moved[0], b, c, kind, axes)] += value * moved[1]
        for pair, factor in lower.move_axes('form', (b, c), root):
            out[(h, *pair, kind, axes)] += value * factor
        physical = (exterior_lower(axes, root) if kind == '84' else
                    symmetric_lower(axes, root))
        for new, factor in physical:
            out[(h, b, c, kind, new)] += value * factor
    return {key: value for key, value in out.items() if value}


def invert(rows):
    d = len(rows)
    work = [[Fraction(z) for z in row] +
            [Fraction(int(i == j)) for j in range(d)]
            for i, row in enumerate(rows)]
    for col in range(d):
        pivot = next(row for row in range(col, d) if work[row][col])
        work[col], work[pivot] = work[pivot], work[col]
        value = work[col][col]
        work[col] = [z / value for z in work[col]]
        for row in range(d):
            if row != col and work[row][col]:
                value = work[row][col]
                work[row] = [a - value * b for a, b in zip(work[row], work[col])]
    inverse = [row[d:] for row in work]
    assert all(sum(rows[i][j] * inverse[j][k] for j in range(d)) == int(i == k)
               for i in range(d) for k in range(d))
    return inverse


def descendants(seed_source, seed_radical, degree):
    natural_keys = list(itertools.combinations(range(9), degree))
    index = {axes: i for i, axes in enumerate(natural_keys)}
    natural = {(0, 1) if degree == 2 else (0, 1, 2): 1}
    echelon = {}
    accepted = []
    queue = deque([(natural, seed_source, seed_radical)])
    dependent = zero = 0
    while queue:
        natural, source, radical = queue.popleft()
        if not natural:
            zero += 1
            assert not source and not radical
            continue
        reduced = {index[key]: Fraction(value) for key, value in natural.items()}
        for pivot, basis in sorted(echelon.items()):
            if reduced.get(pivot):
                factor = reduced[pivot]
                for j, value in basis.items():
                    reduced[j] = reduced.get(j, 0) - factor * value
                    if not reduced[j]:
                        del reduced[j]
        if not reduced:
            dependent += 1
            continue
        pivot = min(reduced)
        factor = reduced[pivot]
        echelon[pivot] = {j: value / factor for j, value in reduced.items()}
        accepted.append((natural, source, radical))
        for root in range(4):
            queue.append((step_natural(natural, root),
                          step_source(source, root),
                          step_radical(radical, root)))
    d = len(natural_keys)
    assert len(accepted) == d
    inverse = invert([[natural.get(key, 0) for key in natural_keys]
                      for natural, _, _ in accepted])
    for natural, source, radical in accepted:
        for root in range(4):
            moved = step_natural(natural, root)
            coefficients = [sum(Fraction(moved.get(natural_keys[j], 0)) *
                                inverse[j][k] for j in range(d)) for k in range(d)]
            expected_source = defaultdict(Fraction)
            expected_radical = defaultdict(Fraction)
            for k, value in enumerate(coefficients):
                if value:
                    for key, term in accepted[k][1].items():
                        expected_source[key] += value * term
                    for key, term in accepted[k][2].items():
                        expected_radical[key] += value * term
            assert {key: value for key, value in expected_source.items() if value} == step_source(source, root)
            assert {key: value for key, value in expected_radical.items() if value} == step_radical(radical, root)
    return natural_keys, accepted, inverse, dependent, zero


def scalar_line(block, high, gram, degree):
    source = defaultdict(int)
    for raw_hook, kind, raw_axes, value in high:
        source[(*raw_hook, kind, tuple(raw_axes))] += value
    radical = {tuple(axes): value for axes, value in block['basis_support']}
    natural_keys, accepted, inverse, dependent, zero = descendants(
        {key: value for key, value in source.items() if value}, radical, degree)
    d = len(natural_keys)
    source_natural, radical_natural = [], []
    for t in range(d):
        s, r = defaultdict(Fraction), defaultdict(Fraction)
        for i in range(d):
            factor = inverse[t][i]
            if factor:
                for key, value in accepted[i][1].items():
                    s[key] += factor * value
                for key, value in accepted[i][2].items():
                    r[key] += factor * value
        source_natural.append({key: value for key, value in s.items() if value})
        radical_natural.append({key: value for key, value in r.items() if value})
    scalar = defaultdict(Fraction)
    for t in range(d):
        partner = int(np.flatnonzero(gram[t])[0])
        factor = Fraction(1, int(gram[t, partner].real))
        for key, source_value in source_natural[t].items():
            for rad, radical_value in radical_natural[partner].items():
                scalar[(*key, rad)] += factor * source_value * radical_value
    scalar = {key: value for key, value in scalar.items() if value}
    assert scalar
    young = defaultdict(Fraction)
    hook_trace = defaultdict(Fraction)
    physical_trace = defaultdict(Fraction)
    for (h, b, c, kind, axes, rad), value in scalar.items():
        if len({h, b, c}) == 3:
            young[(tuple(sorted((h, b, c))), kind, axes, rad)] += (
                value * permutation_sign((h, b, c)))
        hook_trace[(c, kind, axes, rad)] += value * metric2(h, b)
        hook_trace[(b, kind, axes, rad)] -= value * metric2(h, c)
        if kind == '44':
            physical_trace[((h, b, c), rad)] += value * trace44(axes)
    assert not any(young.values())
    assert not any(hook_trace.values())
    assert not any(physical_trace.values())
    assert all(tuple(source0.weight((h, b, c))[i] + source0.weight(axes)[i] +
                     sum(spin.sw(a)[i] for a in rad) for i in range(4)) ==
               (0, 0, 0, 0)
               for (h, b, c, _, axes, rad) in scalar)
    for root in range(4):
        raised = defaultdict(Fraction)
        for (h, b, c, kind, axes, rad), value in scalar.items():
            for (new_h,), factor in source0.external_roots('vector', (h,), root):
                raised[(new_h, b, c, kind, axes, rad)] += value * factor
            for pair, factor in source0.external_roots('form', (b, c), root):
                raised[(h, *pair, kind, axes, rad)] += value * factor
            for new, factor in source0.physical_roots(kind, axes, root):
                raised[(h, b, c, kind, new, rad)] += value * factor
            for position, a in enumerate(rad):
                new = spin.spin_raise(a, root)
                if new is not None:
                    pair = rad[:position] + (new,) + rad[position + 1:]
                    sign = source0.sign(pair)
                    if sign:
                        raised[(h, b, c, kind, axes, tuple(sorted(pair)))] += value * sign
        assert not any(raised.values())
    denominator = math.lcm(*(value.denominator for value in scalar.values()))
    content = math.gcd(*(int(value * denominator) for value in scalar.values()))
    records = [[list((h, b, c)), kind, list(axes), list(rad),
                int(value * denominator) // content]
               for (h, b, c, kind, axes, rad), value in sorted(scalar.items())]
    return {'weight_doubled': block['highest_weight'],
            'natural_dimension': d, 'dependent_paths': dependent,
            'zero_paths': zero, 'lowering_relations_checked': 4 * d,
            'hook_young_residuals': 0, 'hook_metric_trace_residuals': 0,
            'physical_stf_trace_residuals': 0,
            'support': len(records), 'pairing_denominator': denominator,
            'primitive_content': content, 'records': records}


def main():
    highest = json.loads(HIGHEST.read_text())
    radical = json.loads(RADICAL.read_text())
    frame = json.loads(FRAME.read_text())
    assert highest['passed'] and radical['passed'] and frame['passed']
    natural = np.asarray([[complex(*z) for z in row]
                          for row in frame['vector_inverse_numerator']])
    pair_keys = list(itertools.combinations(range(9), 2))
    triple_keys = list(itertools.combinations(range(9), 3))
    grams = []
    for keys in (pair_keys, triple_keys):
        wedge = np.asarray([[np.linalg.det(natural[np.ix_(axes, columns)])
                             for columns in keys] for axes in keys])
        assert np.array_equal(wedge, np.rint(wedge.real) + 1j * np.rint(wedge.imag))
        gram = wedge @ wedge.T
        assert all(np.count_nonzero(gram[i]) == 1 for i in range(len(keys)))
        grams.append(gram)
    lines = []
    for degree, (block, rad) in enumerate(zip(highest['blocks'], radical['irreps']), 2):
        assert block['weight_doubled'] == rad['highest_weight']
        for high in block['basis']:
            lines.append(scalar_line(rad, high, grams[degree - 2], degree))
    assert len(lines) == 16
    report = {'schema': 'hook429_k2_scalar_basis_v1', 'passed': True,
              'radical_degree': 2, 'basis_dimension': 16,
              'support_sizes': [line['support'] for line in lines],
              'lines': lines,
              'boundary': 'Complete exact degree-two scalar coevaluation basis in H429 tensor physical44+84 tensor radical exterior2. Does not compute neighboring operator bands, regular mixed kernels, Fhat image, or irreducibility.',
              'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                               (HIGHEST, RADICAL, FRAME, Path(lower.__file__),
                                Path(source0.__file__), Path(bridge.__file__),
                                Path(spin.__file__),
                                Path(metric2.__code__.co_filename).resolve(),
                                Path(trace44.__code__.co_filename).resolve(),
                                Path(__file__))}}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'supports': report['support_sizes']}))


if __name__ == '__main__':
    main()
