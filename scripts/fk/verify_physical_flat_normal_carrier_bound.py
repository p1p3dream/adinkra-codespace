#!/usr/bin/env python3
"""Check the pinned charge blocks and exact carrier character lower bounds."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
import json
from math import prod
from pathlib import Path


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def add(a, b):
    return tuple(x+y for x, y in zip(a, b, strict=True))


def orbit_weights(n):
    return list(product((-1, 1), repeat=n))


def powers(v, k, symmetric=False):
    op = combinations_with_replacement if symmetric else combinations
    out = Counter()
    for w in op(v, k):
        out[tuple(map(sum, zip(*w, strict=True)))] += 1
    return out


def tensor(a, b):
    return Counter(add(x, y) for x in a for y in b)


def vector_weights(n, odd):
    v = [tuple(s*2 if j == i else 0 for j in range(n))
         for i in range(n) for s in (-1, 1)]
    return v+[(0,)*n] if odd else v


def restrict_last(weights):
    out = Counter()
    for w, count in weights.items():
        out[w[:-1]] += count
    return out


def weyl_dim(w, odd):
    n = len(w)
    rho = tuple(2*(n-1-i)+int(odd) for i in range(n))
    num = add(w, rho)
    ans = prod(Fraction(num[i]+s*num[j], rho[i]+s*rho[j])
               for i, j in combinations(range(n), 2) for s in (-1, 1))
    if odd:
        ans *= prod(Fraction(a, b) for a, b in zip(num, rho, strict=True))
    assert ans.denominator == 1
    return int(ans)


def compose(a, b):
    return tuple((a[j][0], a[j][1]*s) for j, s in b)


def check_normal(cl, tr):
    assert cl['reference_momentum'] == [1, 1]+[0]*9
    assert cl['gamma_columns'] == tr['gamma_columns']
    gamma = [tuple(map(tuple, g)) for g in cl['gamma_columns']]
    c = cl['C_inverse_columns']
    b = tr['translation_i_coefficients']
    for a, (i, x) in enumerate(c):
        for d, (j, y) in enumerate(c):
            k0, k1 = (x*y*b[i][j][v] for v in (0, 1))
            assert k0+k1 == cl['D_bracket_imaginary_coefficients'][a][d]
            assert k0+k1 == 2*int(a == d and a < 16)
            assert k0-k1 == 2*int(a == d and a >= 16)
    ops = [compose(gamma[i], gamma[j]) for i, j in combinations(range(2, 11), 2)]
    identity = tuple((a, 1) for a in range(32))
    minus = tuple((a, -1) for a in range(32))
    for g in ops:
        assert all((i < 16) == (j < 16) for i, (j, _) in enumerate(g))
        assert compose(g, g) == minus
        assert all(g[j] == (i, -s) for i, (j, s) in enumerate(g))
    cartan = [compose(gamma[i], gamma[i+1]) for i in (2, 4, 6, 8)]
    assert all(compose(a, b) == compose(b, a) for a, b in combinations(cartan, 2))
    # Trace the weight projectors for the commuting i Gamma_i Gamma_j.
    # Odd products have zero trace, so no floating point or square roots enter.
    for w in orbit_weights(4):
        for h in range(2):
            trace16 = 0
            for bits in range(16):
                op = identity
                indices = [j for j in range(4) if bits >> j & 1]
                for j in indices:
                    op = compose(op, cartan[j])
                tr0 = sum(s for a, (d, s) in enumerate(op) if a == d and a//16 == h)
                if len(indices) % 2:
                    assert not tr0
                else:
                    trace16 += tr0 * (-1)**(len(indices)//2) * prod(w[j] for j in indices)
            assert trace16 == 16
    return dict(raw_bracket_coefficients=2*32*32, normalized_square_active='1',
                normalized_square_radical='t', q='-4t',
                transverse_rotations=len(ops), unit_weight_multiplicities_per_block=16)


def check_characters():
    v9 = vector_weights(4, True)
    s9 = orbit_weights(4)
    chi44 = powers(v9, 2, True) - Counter({(0,)*4: 1})
    chi84 = powers(v9, 3)
    chi128 = tensor(v9, s9) - Counter(s9)
    radical_pairs = [w for w in s9 if w[0] == 1]
    lifted = Counter()
    for signs in orbit_weights(len(radical_pairs)):
        v = [sum(s*w[j] for s, w in zip(signs, radical_pairs, strict=True)) for j in range(4)]
        assert all(x % 2 == 0 for x in v)
        lifted[tuple(x//2 for x in v)] += 1
    assert lifted == chi44+chi84+chi128 and (0,)*4 in lifted
    summands = {k: (max(c), sum(c.values())) for k, c in
                [('symmetric_tracefree', chi44), ('threeform', chi84),
                 ('gamma_tracefree_vector_spinor', chi128)]}
    assert [d for _, d in summands.values()] == [44, 84, 128]
    assert all(weyl_dim(w, True) == d for w, d in summands.values())
    v10 = vector_weights(5, False)
    fund = [(2, 0, 0, 0, 0), (2, 2, 0, 0, 0), (2, 2, 2, 0, 0),
            (1, 1, 1, 1, -1), (1, 1, 1, 1, 1)]
    dims = [weyl_dim(w, False) for w in fund]
    assert dims == [10, 45, 120, 16, 16]
    pair_dims = {f'{i+1},{j+1}': weyl_dim(add(fund[i], fund[j]), False)
                 for i, j in combinations_with_replacement(range(5), 2)}
    assert min(pair_dims.values()) == 54
    half_spin = [Counter(w for w in orbit_weights(5) if prod(w) == s) for s in (-1, 1)]
    assert all(restrict_last(a) == Counter(s9) for a in half_spin)
    assert restrict_last(Counter(v10)) == Counter(v9)+Counter({(0,)*4: 1})
    assert restrict_last(powers(v10, 2)) == powers(v9, 2)+Counter(v9)
    assert restrict_last(powers(v10, 2, True)-Counter({(0,)*5: 1})) == (
        chi44+Counter(v9)+Counter({(0,)*4: 1}))
    return dict(Spin9_radical_Clifford_simple=summands,
                radical_spin_character_distinct_weights=len(lifted),
                Spin10_fundamental_dimensions=dims, Spin10_weight_pair_dimensions=pair_dims,
                Spin10_smallest_restriction_meeting_44_84_128=54)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('results', type=Path)
    p.add_argument('output', type=Path)
    a = p.parse_args()
    pr = a.results/'physical-fk-pure-primitive-source-20261119'
    dr = a.results/'physical-fk-unchanged-descendant-prolongation-20261119'
    paths = {'clifford': pr/'null-clifford-section-complete-fixture.json',
             'translation': dr/'global-translation-20261119.json',
             'selected_equations': a.results/'physical-component-curvature-quotient-20261119'
                 /'selected-physical-normal-equation-kernel.json',
             'transverse_covariance': a.results/'physical-dual-typed-first-local-gauge-20261119'
                 /'frozen-selected-physical-fourform-normal-gate-20261119'/'Spin9-covariance.json'}
    sh = {k: digest(v) for k, v in paths.items()}
    cl, tr, selected, transverse = (json.loads(x.read_text()) for x in paths.values())
    assert selected['inputs_sha256']['clifford'] == sh['clifford']
    assert transverse['input_sha256']['clifford'] == sh['clifford'] and len(transverse['rotations']) == 36
    assert selected['specialized_curvature_solution_rank_regular_PBW'] == 256
    assert selected['equation_smith_one_active_column']['q'] == 1
    out = dict(schema='11d-flat-carrier-physical-subquotient-capacity-v1', inputs=sh,
               pinned_normal=check_normal(cl, tr), character_checks=check_characters(),
               generic_simple_dimension=2**16, selected_simple_dimension=2**8,
               generic_rank_lower_bound_Spin9=44*2**16, generic_rank_lower_bound_Spin10=54*2**16,
               scope='Bounds for finite central-flat supersymmetry carriers with the indicated covariance and the physical simple as a special active subquotient. No claim that either bound is attained as a flat off-shell F/K construction.')
    a.output.write_text(json.dumps(out, indent=2, sort_keys=True)+'\n')
    print(out['generic_rank_lower_bound_Spin9'], out['generic_rank_lower_bound_Spin10'])


if __name__ == '__main__':
    main()
