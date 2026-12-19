#!/usr/bin/env python3
"""Exact six-gauge-lift reduction of the frozen 37-map defect coordinates."""
from fractions import Fraction
from pathlib import Path
import hashlib
import json

from certify_charge_channel_basis import permutation, product
from fit_p04_internal_vector_variance import solve, ETA

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'docs/11d-offshell-work/P04/charge-channels-20261030'
LAYOUT = json.loads((ROOT / 'docs/11d-offshell-work/P00/legacy-layouts.json').read_text())['formats']['H1760MJ1']
INTERTWINER = json.loads((BASE / 'clifford-intertwiner-basis.json').read_text())
FIT = json.loads((BASE / 'variance-fit.json').read_text())


def fraction_text(value):
    return str(value.numerator) if value.denominator == 1 else f'{value.numerator}/{value.denominator}'


def gauge_rref(rows):
    a = [list(row) for row in rows]
    pivots = []
    for col in range(len(a[0])):
        found = next((r for r in range(len(pivots), len(a)) if a[r][col]), None)
        if found is None:
            continue
        row = len(pivots)
        a[row], a[found] = a[found], a[row]
        scale = a[row][col]
        a[row] = [x / scale for x in a[row]]
        for other in range(len(a)):
            if other != row and a[other][col]:
                factor = a[other][col]
                a[other] = [x - factor * y for x, y in zip(a[other], a[row])]
        pivots.append(col)
        if len(pivots) == len(a):
            break
    assert len(pivots) == 2
    return a, pivots


def main():
    raw = (ROOT / LAYOUT['path']).read_bytes()
    assert hashlib.sha256(raw).hexdigest() == LAYOUT['sha256']
    offset = 8 + 2 * 1024 * 8
    gamma = [permutation(raw[offset + 1024 * i:offset + 1024 * (i + 1)]) for i in range(11)]
    identity = [(i, 1) for i in range(32)]
    groups = []
    for basis_group, fit_group in zip(INTERTWINER['results'], FIT['results']):
        grade = basis_group['charge_form_degree']
        assert grade == fit_group['grade']
        selected = basis_group['selected_product_order_indices']
        witnesses = basis_group['minor_rows']
        matrix = [[w['evaluation'][i] for i in selected] for w in witnesses]
        targets = [[], []]
        for w in witnesses:
            axes = w['form_axes']
            form = identity
            for axis in axes:
                form = product(form, gamma[axis])
            vector = gamma[w['input_vector_axis']]
            actions = [product(form, vector), product(vector, form)]
            metric_pairing = ETA[w['momentum_axis']] if w['momentum_axis'] == w['output_vector_axis'] else 0
            for i, action in enumerate(actions):
                target_row, target_sign = action[w['spinor_input']]
                targets[i].append(metric_pairing * target_sign if target_row == w['spinor_output'] else 0)
        gauge_coordinates = [solve(matrix, target) for target in targets]
        reduced_gauge, pivots = gauge_rref(gauge_coordinates)
        fitted = next(c for c in fit_group['candidates'] if c['mask'] == 10 and c['bad'] == 0)
        frozen = [Fraction(x) for x in fitted['coefficients']]
        quotient = list(frozen)
        removed = []
        for row, pivot in zip(reduced_gauge, pivots):
            coefficient = quotient[pivot]
            removed.append(coefficient)
            quotient = [x - coefficient * y for x, y in zip(quotient, row)]
        assert all(quotient[p] == 0 for p in pivots)
        assert all(frozen[i] == quotient[i] + sum(removed[j] * reduced_gauge[j][i]
                                                for j in range(2)) for i in range(len(frozen)))
        nonpivot = [i for i in range(len(frozen)) if i not in pivots]
        groups.append({'charge_form_degree': grade,
                       'basis_dimension': len(frozen),
                       'gauge_lift_rank': 2,
                       'gauge_pivots': pivots,
                       'gauge_left_coordinates': [fraction_text(x) for x in gauge_coordinates[0]],
                       'gauge_right_coordinates': [fraction_text(x) for x in gauge_coordinates[1]],
                       'frozen_numerator_coordinates': [fraction_text(x) for x in frozen],
                       'quotient_basis_indices': nonpivot,
                       'frozen_quotient_numerator_coordinates': [fraction_text(quotient[i]) for i in nonpivot],
                       'frozen_class_nonzero': any(quotient)})
    assert [g['basis_dimension'] for g in groups] == [10, 13, 14]
    assert [len(g['quotient_basis_indices']) for g in groups] == [8, 11, 12]
    assert all(g['frozen_class_nonzero'] for g in groups)
    receipt = {'schema': 'offshell11-p04-frozen-defect-multiplicity-reduction-v1',
               'source_sha256': LAYOUT['sha256'],
               'intertwiner_basis_sha256': hashlib.sha256((BASE / 'clifford-intertwiner-basis.json').read_bytes()).hexdigest(),
               'variance_fit_sha256': hashlib.sha256((BASE / 'variance-fit.json').read_bytes()).hexdigest(),
               'frozen_numerator_relation': 'actual charge-channel defect coefficients equal the listed numerator coordinates divided by 32, with the certified internal vector/form variance adapter',
               'groups': groups,
               'scope': 'complete output-gauge reduction of the fixed degree-one Lorentz-equivariant fermion defect, before classifying all input-gauge-preserving intertwiners or auxiliary extensions'}
    (BASE / 'frozen-defect-multiplicity.json').write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(json.dumps([{'grade': x['charge_form_degree'], 'gauge_pivots': x['gauge_pivots'],
                       'nonzero_quotient_coordinates': sum(Fraction(v) != 0 for v in x['frozen_quotient_numerator_coordinates'])}
                      for x in groups], sort_keys=True))


if __name__ == '__main__':
    main()
