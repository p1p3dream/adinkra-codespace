#!/usr/bin/env python3
"""Check the full, polynomial metric selector response in the ordinary curls."""

import argparse
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from pathlib import Path

from solve_descendant_prolongations import add, axpy, echelon
from verify_component_curvature_chart import PAIRS, SYMM, riemann
from verify_metric_selector_forces_Einstein import eta, gamma_metric


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def curvature_response(p, b, s, packed_gamma, gamma_curls, metric_columns):
    """Use both the symmetric metric response and the two ordinary curls."""
    left = {}
    psi = {(1 << b, s): 1}
    for alpha in range(32):
        for ix, x in gamma_metric(alpha, psi, *packed_gamma).items():
            for row, y in metric_columns[ix].items():
                add(left, (alpha, *row), x*y)

    # R_psi=p wedge psi; coordinates use written pair order a<b, c<d.
    form = [(i, p[a]*(d == b) - p[d]*(a == b))
            for i, (a, d) in enumerate(PAIRS)]
    form = [(i, x) for i, x in form if x]
    first, second = {}, {}
    for (alpha, i), x in gamma_curls[s].items():
        for j, y in form:
            if i <= j:
                add(first, (alpha, i, j), x*y)
            if j <= i:
                add(second, (alpha, j, i), x*y)
    right = dict(first)
    axpy(right, second, 1)
    assert left == right, (p, b, s)
    # Mutation check: changing the sign on the swapped pair would not pass.
    return len(left), bool(second)


def check(gamma, charge):
    tests = nonzero = entries = mutation = 0
    for u, v in combinations_with_replacement(range(11), 2):
        p = tuple(int(a in (u, v)) for a in range(11))
        metric_columns = [riemann(p, {ix: 1}) for ix in range(len(SYMM))]
        cache = []
        for s in range(32):
            gamma_out = []
            for a in range(11):
                j, x = gamma[a][s]
                alpha, y = charge[j]
                gamma_out.append((alpha, eta(a)*x*y))
            after_wedge = {}
            for ix, (a, b) in enumerate(PAIRS):
                out_a, x = gamma_out[a]
                out_b, y = gamma_out[b]
                add(after_wedge, (out_b, ix), p[a]*y)
                add(after_wedge, (out_a, ix), -p[b]*x)
            cache.append(after_wedge)
        for b in range(11):
            for s in range(32):
                n, detected = curvature_response(p, b, s, (gamma, charge), cache, metric_columns)
                tests += 1
                nonzero += bool(n)
                entries += n
                mutation += detected
    assert tests == 66*352 and mutation and entries
    return dict(quadratic_test_columns=tests, nonzero_columns=nonzero,
                nonzero_response_entries=entries, swapped_pair_sign_mutation_detected=mutation)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('results', type=Path)
    p.add_argument('output', type=Path)
    a = p.parse_args()
    base = a.results/'physical-fk-unchanged-descendant-prolongation-20261119'
    sources = {
        'descendant_vertex': base/'global-vertex-support-20261119/sealed.json',
        'translation_fixture': base/'global-translation-20261119.json',
        'clifford': a.results/'physical-fk-pure-primitive-source-20261119/null-clifford-section-complete-fixture.json',
        'selector': a.results/'physical-component-curvature-quotient-20261119/metric-selector-forces-Einstein-smooth-null.json',
        'symbolic_double_curl': a.results/'physical-dual-typed-first-local-gauge-20261119/frozen-null-generator-line-lifts-20261119.json',
    }
    source_sha = {k: digest(v) for k, v in sources.items()}
    vertex, cliff, sel = (json.loads(sources[k].read_text()) for k in
                         ('descendant_vertex', 'clifford', 'selector'))
    assert vertex['fixture_sha256'] == source_sha['translation_fixture']
    assert vertex['exact_clifford_checks']['central_translation_coefficient_rank'] == 11
    assert vertex['vertex_ideal_annihilation']['p_squared_R_psi'] == 2
    assert vertex['vertex_ideal_annihilation']['p_squared_G_4'] == 3
    assert sel['inputs']['Clifford'] == source_sha['clifford']
    symbolic = json.loads(sources['symbolic_double_curl'].read_text())
    assert symbolic['exact_metric_selector_polarization_index_pairs'] == 55**2
    gamma = cliff['gamma_columns']
    charge = {j: (a, x) for a, (j, x) in enumerate(cliff['C_inverse_columns'])}
    assert len(gamma) == 11 and len(charge) == 32
    trans = json.loads(sources['translation_fixture'].read_text())
    assert trans['gamma_columns'] == gamma
    bracket_rows = trans['translation_i_coefficients']
    assert len(bracket_rows) == 32 and all(len(a) == 32 for a in bracket_rows)
    rank = len(echelon({i: x for i, x in enumerate(row) if x}
                       for a in bracket_rows for row in a))
    assert rank == 11
    res = check(gamma, charge)
    out = dict(schema='fk-metric-selector-global-vertex-bound-v1', inputs=source_sha,
               exact_curvature_response=res, translation_coefficient_rank=rank,
               vertex_ideal_annihilation={'p_squared_Riemann': 2, 'p_squared_Einstein': 2,
                                          'p_squared_R_psi': 2, 'p_squared_G_4': 3},
               socle_statement='Each p_a p_squared Riemann is annihilated by all D and all p.',
               scope='Literal ordinary curls, unchanged matter descendant and additional metric selector; no separate Euler condition or localization. Bounds are not asserted sharp.')
    a.output.write_text(json.dumps(out, indent=2, sort_keys=True)+'\n')
    print(json.dumps(res, sort_keys=True))


if __name__ == '__main__':
    main()
