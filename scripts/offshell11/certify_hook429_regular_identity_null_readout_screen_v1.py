#!/usr/bin/env python3
"""Exact active-active L330 screen of the displayed mixed identity."""

import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator
from certify_hook429_k1_active_factor_v1 import derivative_matrix as odd_to_even
from certify_hook429_k2_active_factor_v1 import derivative_matrix as even_to_odd


ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
PHYSICAL = OLD / 'coupled_vector_320_full_even_factor_physical_v1.json'
RELATION = BASE / 'hook429_low_degree_regular_identity_v1.json'
NULL_SYMBOL = ROOT / 'docs/adynkra-11d-scalar-120-null-symbol-proof-20260913.md'
OUT = BASE / 'hook429_regular_identity_null_readout_screen_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def pair(z):
    assert z.real == int(z.real) and z.imag == int(z.imag)
    return int(z.real), int(z.imag)


def mul(a, b):
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def add(out, key, z):
    out[key][0] += z[0]
    out[key][1] += z[1]


def main():
    physical = json.loads(PHYSICAL.read_text())
    relation = json.loads(RELATION.read_text())
    assert physical['passed'] and relation['passed']
    assert 'kills every' in NULL_SYMBOL.read_text()
    source_lines = next(x for x in physical['source']
                        if x['weight_doubled'] == [0, 0, 0, 0])['lines']
    assert len(source_lines) == 2
    even = even_to_odd()
    odd = odd_to_even()
    _, c, gamma, metric, _ = operator.frame()
    even_edges = {(beta, source): [(int(target), pair(even[beta, source, target]))
                                   for target in np.flatnonzero(even[beta, source])]
                  for beta in range(32) for source in range(44, 128)}
    odd_edges = {(alpha, source): [(int(target), pair(odd[alpha, source, target]))
                                  for target in np.flatnonzero(odd[alpha, source])]
                 for alpha in range(32) for source in range(128)}
    b_cache = {}
    def b_edges(axes):
        axes = tuple(axes)
        if axes not in b_cache:
            b, _ = operator.jet.matrices(gamma, c, metric, axes)
            assert np.array_equal(b.T, -b)
            b_cache[axes] = [(alpha, beta, pair(b[alpha, beta]))
                             for alpha in range(32)
                             for beta in range(alpha + 1, 32)
                             if b[alpha, beta]]
        return b_cache[axes]
    def action(line, mutate=False):
        out = defaultdict(lambda: [0, 0])
        contributions = 0
        for j, (kind, axes, source, real, imag) in enumerate(line['records']):
            assert kind == 'form' and 44 <= source < 128
            coefficient = (real + int(mutate and j == 0), imag)
            for alpha, beta, b in b_edges(axes):
                for middle, first in even_edges[beta, source]:
                    z = mul(coefficient, mul(b, first))
                    for target, second in odd_edges[alpha, middle]:
                        add(out, target, mul(z, second))
                        contributions += 1
        return {key: value for key, value in out.items() if value != [0, 0]}, contributions
    line_reports = []
    for line in source_lines:
        output, contributions = action(line)
        assert not output and contributions > 0
        line_reports.append({'source_records': len(line['records']),
                             'exact_integer_contributions': contributions,
                             'nonzero_active_L330_coordinates': len(output)})
    mutated, _ = action(source_lines[0], mutate=True)
    assert len(mutated) == 8
    assert any(value != [0, 0] for value in mutated.values())
    old = relation['source_gaussian_integers'][:7]
    assert old[0] == [0, 1216512] and old[1] == [0, -101376]
    assert all(old[j] == [0, 0] for j in range(2, 6))
    assert old[6] == [-99, 0]
    # The degree-one old line is a vector source, so L330 reads only these
    # two degree-zero four-form lines. Their active-active images vanish.
    report = {
        'schema': 'hook429_regular_identity_null_readout_screen_v1',
        'passed': True,
        'source_radical_degree_zero_old_fourform_lines': 2,
        'line_checks': line_reports,
        'mutated_first_record_output_support': len(mutated),
        'displayed_relation_active_active_L330_null_output_support': 0,
        'pointwise_Fhat0_L330_null_output_support': 0,
        'proof': 'The active-active two-D L330 action of each of the two old degree-zero four-form source lines cancels exactly on all 128 physical even coordinates using Python integer Gaussian arithmetic. The only other old term in the displayed relation is a degree-one vector and is not read by L330. Every remaining L330 term at s=0 has positive radical degree, which the previously sealed Fhat null symbol kills. Therefore the pointwise Fhat(0)L330 value of this relation is zero.',
        'boundary': 'Pointwise null readout of one displayed mixed relation only. Zero pointwise image does not determine its generic Fhat image, s-adic intrinsic image after saturation, old C_sigma source membership, gauge descent, odd16 head or irreducibility.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (PHYSICAL, RELATION, NULL_SYMBOL,
                          Path(operator.__file__),
                          Path(odd_to_even.__code__.co_filename).resolve(),
                          Path(even_to_odd.__code__.co_filename).resolve(),
                          Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'line_checks': line_reports,
                      'mutation_support': len(mutated)}))


if __name__ == '__main__':
    main()
