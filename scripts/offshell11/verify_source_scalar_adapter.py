#!/usr/bin/env python3
"""Exact complexified scale check; no real Majorana conversion is asserted."""
import json
from fractions import Fraction


class Qisqrt2:
    """a + b*i + c*sqrt(2) + d*i*sqrt(2), with rational coefficients."""
    def __init__(self, entries):
        self.v = tuple(Fraction(x) for x in entries)
        assert len(self.v) == 4

    def __add__(self, other):
        return Qisqrt2(a + b for a, b in zip(self.v, other.v))

    def __neg__(self):
        return Qisqrt2(-a for a in self.v)

    def __sub__(self, other):
        return self + -other

    def __mul__(self, other):
        out = [Fraction(0) for _ in range(4)]
        for j, a in enumerate(self.v):
            for k, b in enumerate(other.v):
                ie = (j % 2) + (k % 2)
                re = (j // 2) + (k // 2)
                factor = (-1 if ie == 2 else 1) * (2 if re == 2 else 1)
                out[(ie % 2) + 2 * (re % 2)] += factor * a * b
        return Qisqrt2(out)

    def __eq__(self, other):
        return self.v == other.v

    def text(self):
        return [f'{x.numerator}/{x.denominator}' for x in self.v]


def q(x):
    return Qisqrt2((Fraction(x), 0, 0, 0))


one, i, r = q(1), Qisqrt2((0, 1, 0, 0)), Qisqrt2((0, 0, 1, 0))
zero = q(0)
assert i * i == -one and r * r == q(2) and i * r == r * i
zeta, chi, s = i, -i, i
A = -i * chi * zeta * q(Fraction(1, 8))
C = q(Fraction(-1, 2))
results = []
for branch in (1, -1):
    k = q(branch) * i * r * q(Fraction(1, 8))
    B = -chi * k
    D = q(2) * i * zeta * k
    a = one
    b = q(branch) * i * r * q(Fraction(1, 2))
    c = q(Fraction(-1, 2))
    d = i * q(Fraction(1, 4))
    residuals = [a * A - c * d,
                 b * B - c * d,
                 c * s * C - a * d,
                 c * s * D - b * d,
                 k * k + q(Fraction(1, 32)),
                 zeta * zeta + one,
                 q(2) * d * d - s * i * chi * zeta * q(Fraction(1, 8))]
    assert all(x == zero for x in residuals)
    assert c * s * (-D) != b * d  # Flux-sign mutation.
    results.append({
        'ktilde_branch': branch,
        'a_metric': a.text(),
        'b_three_form': b.text(),
        'c_gravitino': c.text(),
        'd_susy_parameter': d.text(),
        'ktilde': k.text(),
        'four_arrow_residuals': [x.text() for x in residuals[:4]],
        'branch_relation_residuals': [x.text() for x in residuals[4:6]],
        'translation_source_ghost_residual': residuals[6].text(),
        'flux_sign_mutation_detected': True,
    })
chi_control = one
control_results = []
for branch in (1, -1):
    k = q(branch) * i * r * q(Fraction(1, 8))
    A_control = -i * chi_control * zeta * q(Fraction(1, 8))
    B_control = -chi_control * k
    D_control = q(2) * i * zeta * k
    a, b = one, q(branch) * i * r * q(Fraction(1, 2))
    c = (one + i) * r * q(Fraction(1, 4))
    d = (one - i) * r * q(Fraction(1, 8))
    residuals = [a * A_control - c * d,
                 b * B_control - c * d,
                 c * s * C - a * d,
                 c * s * D_control - b * d,
                 q(2) * d * d - s * i * chi_control * zeta * q(Fraction(1, 8))]
    assert all(x == zero for x in residuals)
    control_results.append({
        'ktilde_branch': branch,
        'dirac_bar_phase_chi': chi_control.text(),
        'a_metric': a.text(),
        'b_three_form': b.text(),
        'c_gravitino': c.text(),
        'd_susy_parameter': d.text(),
        'arrow_and_ghost_residuals': [x.text() for x in residuals],
    })
print(json.dumps({
    'schema': 'offshell11-source-scalar-adapter-v2',
    'coefficient_field': 'Q(i,sqrt(2)), basis [1,i,sqrt(2),i*sqrt(2)]',
    'source_signature': '(+,-,...,-)',
    'stored_signature': '(-,+,...,+)',
    'gamma_phase_zeta': zeta.text(),
    'dirac_bar_phase_chi': chi.text(),
    'dirac_bar_phase_source': 'arXiv:0901.3954 Part II Eq.(3frs5); distinct from charge-conjugation matrix Eq.(3frs7)',
    'fourier_phase_s': s.text(),
    'source_arrow_factors': {'metric_BF': A.text(), 'threeform_BF_by_branch': [(-chi * (q(t) * i * r * q(Fraction(1, 8)))).text() for t in (1, -1)],
                             'metric_FB': C.text(), 'threeform_FB_by_branch': [(q(2) * i * zeta * (q(t) * i * r * q(Fraction(1, 8)))).text() for t in (1, -1)]},
    'printed_dirac_bar_branches': results,
    'algebraic_chi_one_control_not_printed_bar': control_results,
    'scope': 'chosen source-compatible complex Clifford and Dirac bar realization; real field/parameter, Fourier and Euler joins remain open',
    'physical_adapter_complete': False,
}, indent=2, sort_keys=True))
