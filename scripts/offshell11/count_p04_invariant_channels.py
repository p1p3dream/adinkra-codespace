#!/usr/bin/env python3
"""Character-count targets for complete degree-one B5 defect intertwiners."""
from collections import Counter
from itertools import combinations, permutations, product
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'docs/11d-offshell-work/P04/charge-channels-20261030/invariant-counts.json'
ZERO = (0, 0, 0, 0, 0)
VECTOR_WEIGHTS = [ZERO] + [tuple(sign if j == i else 0 for j in range(5))
                           for i in range(5) for sign in (-1, 1)]


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def convolve(a, b):
    result = Counter()
    for wa, ma in a.items():
        for wb, mb in b.items():
            result[add(wa, wb)] += ma * mb
    return result


def exterior(k):
    result = Counter()
    for choice in combinations(VECTOR_WEIGHTS, k):
        weight = ZERO
        for v in choice:
            weight = add(weight, v)
        result[weight] += 1
    assert sum(result.values()) == [1, 11, 55, 165, 330, 462][k]
    return result


def permutation_sign(p):
    return -1 if sum(p[i] > p[j] for i in range(5) for j in range(i + 1, 5)) % 2 else 1


RHO2 = (9, 7, 5, 3, 1)
WEYL_TERMS = Counter()
for perm in permutations(range(5)):
    p_sign = permutation_sign(perm)
    for signs in product((-1, 1), repeat=5):
        weight = tuple((RHO2[i] - signs[i] * RHO2[perm[i]]) // 2 for i in range(5))
        WEYL_TERMS[weight] += p_sign * signs[0] * signs[1] * signs[2] * signs[3] * signs[4]
assert len(WEYL_TERMS) == 3840


def invariant_dimension(character):
    return sum(sign * character.get(weight, 0) for weight, sign in WEYL_TERMS.items())


def main():
    ext = [exterior(k) for k in range(6)]
    spinor_square = Counter()
    for left in product((-1, 1), repeat=5):
        for right in product((-1, 1), repeat=5):
            spinor_square[tuple((a + b) // 2 for a, b in zip(left, right))] += 1
    exterior_sum = Counter()
    for character in ext:
        exterior_sum.update(character)
    assert spinor_square == exterior_sum
    vec = ext[1]
    assert invariant_dimension(vec) == 0
    assert invariant_dimension(convolve(vec, vec)) == 1
    assert invariant_dimension(convolve(convolve(vec, vec), vec)) == 0
    assert invariant_dimension(convolve(convolve(vec, vec), convolve(vec, vec))) == 3
    for k in range(6):
        assert invariant_dimension(convolve(ext[k], ext[k])) == 1
    vec3 = convolve(convolve(vec, vec), vec)
    rows = []
    for charge_degree in (1, 2, 5):
        left = convolve(ext[charge_degree], vec3)
        by_spinor_form = [invariant_dimension(convolve(left, ext[k])) for k in range(6)]
        assert all(n >= 0 for n in by_spinor_form)
        gauge_left = convolve(ext[charge_degree], vec)
        gauge_by_spinor_form = [invariant_dimension(convolve(gauge_left, ext[k])) for k in range(6)]
        assert all(n >= 0 for n in gauge_by_spinor_form)
        rows.append({'charge_degree': charge_degree,
                     'spinor_bilinear_form_degrees_0_to_5': by_spinor_form,
                     'total_invariant_multiplicity': sum(by_spinor_form),
                     'degree_zero_gauge_lift_multiplicity': sum(gauge_by_spinor_form),
                     'unrestricted_output_gauge_quotient_multiplicity': sum(by_spinor_form) - sum(gauge_by_spinor_form)})
    receipt = {'schema': 'offshell11-p04-degree1-character-targets-v1',
               'group': 'complexified Spin(11), type B5',
               'domain_character': 'Lambda^r(V) tensor V(momentum) tensor (V tensor S)(output) tensor (V tensor S)(input)',
               'identity': 'S tensor S = direct sum Lambda^k(V), k=0..5',
               'method': 'weight convolution and Weyl-denominator alternating coefficient at rho',
               'control_invariants': {'V': 0, 'V_tensor_V': 1, 'V_cubed': 0, 'V_fourth': 3,
                                      'Lambda_k_squared_for_k_0_to_5': [1] * 6,
                                      'spinor_square_equals_exterior_sum_weightwise': True},
               'rows': rows,
               'scope': 'character multiplicity targets only; not constructed Clebsch-Gordan maps, gauge-compatible maps, or defect-class multiplicities'}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(json.dumps(rows, sort_keys=True))


if __name__ == '__main__':
    main()
