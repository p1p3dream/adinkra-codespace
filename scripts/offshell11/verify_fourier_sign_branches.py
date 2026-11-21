#!/usr/bin/env python3
"""Exact check of both formal Fourier signs in the complex source adapter."""
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
prior = json.loads((ROOT / 'docs/11d-offshell-work/P00/source-scalar-adapter-v2.json').read_text())
assert prior['schema'] == 'offshell11-source-scalar-adapter-v2'


class Number:
    def __init__(self, values):
        self.values = tuple(Fraction(x) for x in values)
        assert len(self.values) == 4

    def __add__(self, other):
        return Number(a + b for a, b in zip(self.values, other.values))

    def __neg__(self):
        return Number(-a for a in self.values)

    def __sub__(self, other):
        return self + -other

    def __mul__(self, other):
        output = [Fraction(0) for _ in range(4)]
        for j, a in enumerate(self.values):
            for k, b in enumerate(other.values):
                ie, re = (j % 2) + (k % 2), (j // 2) + (k // 2)
                output[(ie % 2) + 2 * (re % 2)] += (
                    a * b * (-1 if ie == 2 else 1) * (2 if re == 2 else 1))
        return Number(output)

    def __eq__(self, other):
        return self.values == other.values

    def text(self):
        return [f'{x.numerator}/{x.denominator}' for x in self.values]


def q(value):
    return Number((value, 0, 0, 0))


zero, one = q(0), q(1)
i, root2 = Number((0, 1, 0, 0)), Number((0, 0, 1, 0))
assert i * i == -one and root2 * root2 == q(2)
zeta, chi = i, -i
A = -i * chi * zeta * q(Fraction(1, 8))
C = q(Fraction(-1, 2))
assert A.text() == prior['source_arrow_factors']['metric_BF']
results = []
for fourier_sign in (1, -1):
    s = q(fourier_sign) * i
    a = one
    d = i * q(Fraction(1, 4)) if fourier_sign == 1 else q(Fraction(1, 4))
    c = q(Fraction(-1, 2)) if fourier_sign == 1 else -i * q(Fraction(1, 2))
    for interaction_sign in (1, -1):
        k = q(interaction_sign) * i * root2 * q(Fraction(1, 8))
        b = q(interaction_sign) * i * root2 * q(Fraction(1, 2))
        B, D = -chi * k, q(2) * i * zeta * k
        residuals = [a * A - c * d, b * B - c * d,
                     c * s * C - a * d, c * s * D - b * d,
                     k * k + q(Fraction(1, 32)),
                     q(2) * d * d - s * i * chi * zeta * q(Fraction(1, 8))]
        assert all(item == zero for item in residuals)
        assert c * (-s) * C != a * d  # Wrong Fourier sign with unchanged scales.
        assert b * b == q(Fraction(-1, 2))
        # Hessian factors are s^2/a^2 for metric and -s^2/b^2 for form.
        assert s * s == -one and c * c == q(Fraction(fourier_sign, 4))
        assert i * s == q(-fourier_sign)
        # Fermion action factor: (i/2)*s/c^2 = -2 in both branches.
        fermion_numerator = i * s * q(Fraction(1, 2))
        assert fermion_numerator == q(-2 * Fraction(fourier_sign, 4))
        results.append({'fourier_sign': fourier_sign,
                        'interaction_sign': interaction_sign,
                        's': s.text(), 'b': b.text(), 'c': c.text(), 'd': d.text(),
                        'arrow_and_ghost_residuals': [item.text() for item in residuals],
                        'formal_action_coefficients_metric_form_fermion':
                        ['-1/2', '-1', '-2'],
                        'wrong_fourier_sign_with_fixed_scales_detected': True})
        if fourier_sign == 1:
            matching = next(item for item in prior['printed_dirac_bar_branches']
                            if item['ktilde_branch'] == interaction_sign)
            assert all(Number(matching[key]) == value for key, value in
                       [('a_metric', a), ('b_three_form', b),
                        ('c_gravitino', c), ('d_susy_parameter', d)])

print(json.dumps({
    'schema': 'offshell11-fourier-sign-branches-v1',
    'coefficient_field': 'Q(i,sqrt(2)), basis [1,i,sqrt(2),i*sqrt(2)]',
    'basis_of_comparison': 'source-scalar-adapter-v2.json',
    'branches': results,
    'all_four_branches_pass': True,
    'scope': 'formal complex scalar and free-action checks for both derivative phases; no source Fourier convention, real Majorana/Grassmann bridge or off-shell closure',
}, indent=2, sort_keys=True))
