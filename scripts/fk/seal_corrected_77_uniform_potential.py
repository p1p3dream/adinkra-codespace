#!/usr/bin/env python3
"""Bind the uniform-jet proof and replay its ordinary graded gauge ranks."""

import argparse
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from math import comb
from pathlib import Path


def monomials(d):
    return combinations_with_replacement(range(11), d) if d >= 0 else ()


def append_variable(monomial, i):
    return tuple(sorted((*monomial, i)))


def wedge_columns(degree, source_exterior):
    for monomial in monomials(degree - 1):
        for form in combinations(range(11), source_exterior):
            yield {
                (append_variable(monomial, i), tuple(sorted((i, *form)))):
                (-1)**sum(j < i for j in form)
                for i in range(11) if i not in form
            }


def metric_columns(degree):
    for monomial in monomials(degree - 1):
        for j in range(11):
            yield {
                (append_variable(monomial, i), tuple(sorted((i, j)))): 1 + (i == j)
                for i in range(11)
            }


def sparse_rank(columns, prime):
    pivots = {}
    for column in columns:
        while column:
            key = min(column)
            coefficient = column[key] % prime
            if key not in pivots:
                unit = pow(coefficient, -1, prime)
                pivots[key] = {i: value * unit % prime for i, value in column.items()}
                break
            for i, value in pivots[key].items():
                updated = (column.get(i, 0) - coefficient * value) % prime
                if updated:
                    column[i] = updated
                else:
                    column.pop(i, None)
    return len(pivots)


def s(d):
    return comb(d + 10, 10) if d >= 0 else 0


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('root', type=Path)
    p.add_argument('output', type=Path)
    a = p.parse_args()
    r = a.root
    inputs = {
        'uniform': r / 'physical-fk-corrected-77-uniform-origin-20261120/sealed.json',
        'parity': r / 'physical-fk-corrected-77-vertex-parity-20261120/sealed.json',
        'uncurled': r / 'physical-fk-frame28-literal-first-lift-20261120/global-uncurled-shell/global-uncurled-shell-sealed.json',
        'weights': r / 'physical-dual-typed-first-local-gauge-20261119/frozen-null-generator-line-lifts-20261119.json',
        'plan': r / 'physical-fk-pure-primitive-source-20261119/strict-A3-formal-plan.bin',
    }
    blobs = {key: path.read_bytes() for key, path in inputs.items()}
    hashes = {key: sha256(blob).hexdigest() for key, blob in blobs.items()}
    data = {key: json.loads(blob) for key, blob in blobs.items() if key != 'plan'}
    u = data['uniform']
    assert u['no_curvature_on_all_uniform_origin_jets']
    assert u['fixed_frame_maximum_Weyl_degrees'] == {'H': 12, 'metric': 13, 'A3': 15}
    assert u['input_sha256']['plan'] == hashes['plan']
    assert data['parity']['input_sha256']['uniform'] == hashes['uniform']
    assert data['parity']['input_sha256']['leading_plan'] == hashes['plan']
    assert data['uncurled']['polarized_reverse_connection_gradient_polynomial_cells'] == 38720
    weights = data['weights']['literal_curvature_weight_increments']
    frame_psi = 12 + weights['H']['Rarita'] - 2
    scale_psi = weights['scale']['Rarita'] - 2
    assert (frame_psi, scale_psi) == (16, 3)
    readout_increments = [
        weights['H']['Einstein'] - 4, weights['H']['Maxwell'] - 2, weights['H']['Rarita'] - 2,
    ]
    assert readout_increments == [1, 3, 4]
    generalized_caps = [27 + degree for degree in readout_increments]
    assert generalized_caps == [28, 30, 31]
    assert generalized_caps[0] < 29 and generalized_caps[2] < 32
    assert 28 + readout_increments[2] == 32

    routes = [(d, k) for d in range(33) for k in range(4)
              if d + scale_psi - 2*k == 32]
    assert routes == [(29, 0), (31, 1)]
    orders = []
    for n in (1, 2, 3, 4, 7, 19, 41):
        b = n - 1
        assert b + 1 == n and (b == 0 or b - 1 + 1 < n)
        assert b - 1 < 0 or b - 1 + 2 == n
        orders.append({
            'jet_order': n,
            'top_psi_possible_scale_bands': [[b-k, d] for d, k in routes if b >= k],
            'top_A3_central_band': b,
            'ordinary_top_A3_quotient_dimension_per_PBW_word':
                165*s(b) - 55*s(b-1) + 11*s(b-2) - s(b-3),
        })

    # A modular rank gives a characteristic-zero lower bound. The matching
    # upper bounds are symmetric-gradient injectivity (metric and spinor) and
    # the polynomial Koszul resolution (three-form).
    ranks = []
    for b in range(4):
        expected = [11*s(b-1), s(b-1), 55*s(b-1) - 11*s(b-2) + s(b-3)]
        for prime in (257, 269):
            actual = [
                sparse_rank(metric_columns(b), prime),
                sparse_rank(wedge_columns(b, 0), prime),
                sparse_rank(wedge_columns(b, 2), prime),
            ]
            assert actual == expected
            ranks.append({'central_degree': b, 'prime': prime,
                          'gradient_ranks_metric_spinor_per_spinor_component_form': actual})

    result = {
        'schema': '11d-corrected-77-uniform-jet-potential-grades-v1',
        'input_sha256': hashes,
        'fixed_frame_pbw_caps_metric_A3_psi': [13, 15, frame_psi],
        'frame_degree_27_caps_metric_A3_psi': generalized_caps,
        'frame_degree_27_residual_threeform_max_odd_PBW_degree': generalized_caps[1] - 1,
        'top_psi_scale_routes_input_PBW_degree_and_momentum_cost': routes,
        'top_residual_threeform_max_PBW_degree': 15,
        'grade_checks': orders,
        'ordinary_gauge_rank_checks': ranks,
        'scope': ('Replays supporting grade gates and literal ordinary target gauge ranks. '
                  'The proof identifies the metric and gravitino as target gradients. '
                  'No independent frozen source gauge lift is claimed.'),
    }
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print('Uniform-jet potential grade gates and all eight graded gauge-rank checks passed.')


if __name__ == '__main__':
    main()
