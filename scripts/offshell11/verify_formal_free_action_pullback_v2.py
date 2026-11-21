#!/usr/bin/env python3
"""Cross-check the conditional complex free-action scale across three sectors."""
import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P00 = ROOT / 'docs/11d-offshell-work/P00'


def read(name):
    return json.loads((P00 / name).read_text())


scalar = read('source-scalar-adapter-v2.json')
metric = read('source-metric-hessian-v1.json')
form = read('source-form-hessian-v1.json')
fermion = read('source-gravitino-kinetic-v1.json')
assert scalar['schema'] == 'offshell11-source-scalar-adapter-v2'
assert metric['identity'] == 'source independent-coordinate metric Hessian = stored KB metric block'
assert form['identity'] == 'source independent-coordinate three-form Hessian = -stored KB three-form block'
assert fermion['identity'] == 'source free Rarita-Schwinger coefficient divided by i/2 = stored KF'
assert metric['EQSUSYP1_sha256'] == form['EQSUSYP1_sha256'] == fermion['EQSUSYP1_sha256']
assert sum(x['coefficients_checked'] for x in (metric, form, fermion)) == 3_447_290


def field_value(entries):
    return tuple(Fraction(item) for item in entries)


def multiply(x, y):
    output = [Fraction(0)] * 4
    for j, a in enumerate(x):
        for k, b in enumerate(y):
            ie = (j % 2) + (k % 2)
            re = (j // 2) + (k // 2)
            output[(ie % 2) + 2 * (re % 2)] += a * b * (-1 if ie == 2 else 1) * (2 if re == 2 else 1)
    return tuple(output)


def rational(x):
    assert x[1:] == (0, 0, 0)
    return x[0]


i = (Fraction(0), Fraction(1), Fraction(0), Fraction(0))
s = field_value(scalar['fourier_phase_s'])
assert s == i and rational(multiply(s, s)) == -1
branches = []
for item in scalar['printed_dirac_bar_branches']:
    a2 = rational(multiply(field_value(item['a_metric']), field_value(item['a_metric'])))
    b2 = rational(multiply(field_value(item['b_three_form']), field_value(item['b_three_form'])))
    c2 = rational(multiply(field_value(item['c_gravitino']), field_value(item['c_gravitino'])))
    assert (a2, b2, c2) == (Fraction(1), Fraction(-1, 2), Fraction(1, 4))
    # Bosons use S=1/2 field*Hessian*field. The odd action uses its
    # printed i/2 directly, with the right-derivative convention kept separate.
    metric_hessian = Fraction(-1) / a2
    form_hessian = Fraction(1) / b2
    metric_action = metric_hessian / 2
    form_action = form_hessian / 2
    fermion_action = Fraction(-1, 2) / c2
    assert (metric_hessian, form_hessian, metric_action, form_action,
            fermion_action) == (-1, -2, Fraction(-1, 2), -1, -2)
    branches.append({'ktilde_branch': item['ktilde_branch'],
                     'field_scale_squares': [str(a2), str(b2), str(c2)],
                     'formal_action_coefficients_metric_form_fermion':
                     [str(metric_action), str(form_action), str(fermion_action)]})
assert sorted(x['ktilde_branch'] for x in branches) == [-1, 1]

report_path = ROOT / 'results/component_susy_euler_polynomial_v1/device.json'
report_bytes = report_path.read_bytes()
report = json.loads(report_bytes)
historical_compatibility_ratios = [Fraction(n, d) for n, d in zip(
    report['boson_kinetic_numerators'], report['boson_kinetic_denominators'])]
assert historical_compatibility_ratios == [Fraction(-1, 4), Fraction(-1, 2)]
formal_action_ratios_to_fermion = [Fraction(-1, 2) / Fraction(-2), Fraction(-1) / Fraction(-2)]
assert formal_action_ratios_to_fermion == [-x for x in historical_compatibility_ratios]

print(json.dumps({
    'schema': 'offshell11-formal-free-action-pullback-v2',
    'source_receipts': ['source-scalar-adapter-v2.json', 'source-metric-hessian-v1.json',
                        'source-form-hessian-v1.json', 'source-gravitino-kinetic-v1.json'],
    'checked_source_operator_coefficients': 3_447_290,
    'EQSUSYP1_sha256': metric['EQSUSYP1_sha256'],
    'historical_euler_report_sha256': hashlib.sha256(report_bytes).hexdigest(),
    'complex_branches': branches,
    'relative_kinetic_comparison': {
        'historical_operator_product_ratios_y_over_6x': [str(x) for x in historical_compatibility_ratios],
        'negative_formal_boson_to_fermion_action_ratios': [str(-x) for x in formal_action_ratios_to_fermion],
        'status': 'exact numerical agreement; the producer ratios are not absolute action coefficients, and the variation sign/pairing bridge remains unproved',
    },
    'scope': 'algebraic pullback of pinned free operators under the chosen complex field and Fourier phases; no action-normalization scale, source-imposed real star, BV, Euler homotopy, nonlinear invariance or off-shell claim',
}, indent=2, sort_keys=True))
