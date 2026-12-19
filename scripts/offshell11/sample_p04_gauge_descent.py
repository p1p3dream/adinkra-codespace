#!/usr/bin/env python3
"""Sample exact relation-preservation equations in the 37-map Clifford basis."""
from fractions import Fraction
from functools import reduce
from itertools import combinations
from math import gcd, lcm
from pathlib import Path
import hashlib
import json
import random

from certify_charge_channel_basis import permutation, product
from verify_p04_first_slice_rank import rref

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'docs/11d-offshell-work/P04/charge-channels-20261030'
LAYOUT = json.loads((ROOT / 'docs/11d-offshell-work/P00/legacy-layouts.json').read_text())['formats']['H1760MJ1']
INTERTWINER = json.loads((BASE / 'clifford-intertwiner-basis.json').read_text())
REDUCTION = json.loads((BASE / 'frozen-defect-multiplicity.json').read_text())
ETA = [-1] + [1] * 10
PRIME = 65521


def action_column(factors, order, spinor):
    sign = 1
    for factor in reversed(order):
        spinor, next_sign = factors[factor][spinor]
        sign *= next_sign
    return spinor, sign


def add_rank_row(row, echelon):
    reduced = [x % PRIME for x in row]
    for pivot, basis in echelon:
        factor = reduced[pivot]
        if factor:
            reduced = [(x - factor * y) % PRIME for x, y in zip(reduced, basis)]
    pivot = next((i for i, x in enumerate(reduced) if x), None)
    if pivot is None:
        return False
    inv = pow(reduced[pivot], PRIME - 2, PRIME)
    echelon.append((pivot, [(x * inv) % PRIME for x in reduced]))
    return True


def nullspace(rows, width):
    reduced, pivots = rref(rows, width)
    free = [i for i in range(width) if i not in pivots]
    vectors = []
    for column in free:
        v = [Fraction(0)] * width
        v[column] = Fraction(1)
        for row, pivot in enumerate(pivots):
            v[pivot] = -reduced[row][column]
        denominator = reduce(lcm, (x.denominator for x in v), 1)
        values = [int(x * denominator) for x in v]
        common = reduce(gcd, (abs(x) for x in values), 0)
        values = [x // common for x in values]
        if values[column] < 0:
            values = [-x for x in values]
        assert all(sum(a * b for a, b in zip(row, values)) == 0 for row in rows)
        vectors.append(values)
    return pivots, vectors


def main():
    raw = (ROOT / LAYOUT['path']).read_bytes()
    assert hashlib.sha256(raw).hexdigest() == LAYOUT['sha256']
    offset = 8 + 2 * 1024 * 8
    gamma = [permutation(raw[offset + 1024 * i:offset + 1024 * (i + 1)]) for i in range(11)]
    identity = [(i, 1) for i in range(32)]
    results = []
    for group, reduced_group in zip(INTERTWINER['results'], REDUCTION['groups']):
        grade = group['charge_form_degree']
        assert grade == reduced_group['charge_form_degree']
        orders = group['selected_product_orders']
        forms = list(combinations(range(11), grade))
        form_cache = {}
        echelon = []
        independent = []
        rng = random.Random(77000 + grade)
        trials = 5000
        for trial in range(trials):
            axes = forms[rng.randrange(len(forms))]
            if axes not in form_cache:
                action = identity
                for axis in axes:
                    action = product(action, gamma[axis])
                form_cache[axes] = action
            i = rng.randrange(11)
            j = rng.randrange(11)
            if i > j:
                i, j = j, i
            a = rng.randrange(11)
            if i == j and a == i:
                continue
            spinor_input = rng.randrange(32)
            terms = [(i, a, j, 1)]
            if i != j:
                terms.append((j, a, i, 1))
                if a == i:
                    terms.append((j, j, j, -ETA[i] * ETA[j]))
                elif a == j:
                    terms.append((i, i, i, -ETA[i] * ETA[j]))
            by_output = {}
            for momentum, output_vector, input_vector, scale in terms:
                factors = [form_cache[axes], gamma[momentum], gamma[output_vector], gamma[input_vector]]
                for map_index, order in enumerate(orders):
                    output, sign = action_column(factors, order, spinor_input)
                    row = by_output.setdefault(output, [0] * len(orders))
                    row[map_index] += scale * sign
            for output, row in sorted(by_output.items()):
                if add_rank_row(row, echelon):
                    independent.append({'form_axes': list(axes), 'momentum_pair': [i, j],
                                        'output_vector': a, 'spinor_input': spinor_input,
                                        'spinor_output': output, 'constraint_row': row})
        matrix = [entry['constraint_row'] for entry in independent]
        pivots, kernel = nullspace(matrix, len(orders))
        assert len(pivots) == len(echelon)
        left = [Fraction(x) for x in reduced_group['gauge_left_coordinates']]
        right = [Fraction(x) for x in reduced_group['gauge_right_coordinates']]
        frozen = [Fraction(x) for x in reduced_group['frozen_numerator_coordinates']]
        assert all(sum(x * y for x, y in zip(row, left)) == 0 for row in matrix)
        assert all(sum(x * y for x, y in zip(row, right)) == 0 for row in matrix)
        assert all(sum(x * y for x, y in zip(row, frozen)) == 0 for row in matrix)
        results.append({'grade': grade, 'basis_dimension': len(orders),
                        'sampled_trials': trials, 'sampled_constraint_rank': len(pivots),
                        'candidate_descent_dimension': len(kernel),
                        'pivot_columns': pivots,
                        'independent_constraint_rows': independent,
                        'candidate_integer_kernel': kernel,
                        'gauge_lifts_and_frozen_defect_satisfy_sampled_constraints': True})
    receipt = {'schema': 'offshell11-p04-sampled-gauge-descent-v1',
               'source_sha256': LAYOUT['sha256'], 'prime': PRIME,
               'results': results,
               'scope': 'sampled necessary constraints only; candidate kernel is not complete until full polynomial coefficient verification'}
    (BASE / 'sampled-gauge-descent.json').write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(json.dumps([{'grade': r['grade'], 'rank': r['sampled_constraint_rank'],
                       'candidate_kernel': r['candidate_descent_dimension']} for r in results], sort_keys=True))


if __name__ == '__main__':
    main()
