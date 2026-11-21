#!/usr/bin/env python3
"""Complete degree-one Lorentz intertwiner bases from Clifford product orders."""
from itertools import combinations, permutations
from pathlib import Path
import hashlib
import json
import random

from certify_charge_channel_basis import permutation

ROOT = Path(__file__).resolve().parents[2]
LAYOUT = json.loads((ROOT / 'docs/11d-offshell-work/P00/legacy-layouts.json').read_text())['formats']['H1760MJ1']
SOURCE = ROOT / LAYOUT['path']
OUT = ROOT / 'docs/11d-offshell-work/P04/charge-channels-20261030/clifford-intertwiner-basis.json'
PRIME = 65521
ORDERS = list(permutations(range(4)))
TARGET = {1: 10, 2: 13, 5: 14}


def evaluation(actions, vector_input, spinor_output):
    row = []
    for order in ORDERS:
        spin = vector_input
        sign = 1
        for factor in reversed(order):
            spin, next_sign = actions[factor][spin]
            sign *= next_sign
        row.append(sign if spin == spinor_output else 0)
    return row


def add_row(row, echelon):
    reduced = [x % PRIME for x in row]
    for pivot, basis in echelon:
        factor = reduced[pivot]
        if factor:
            reduced = [(x - factor * y) % PRIME for x, y in zip(reduced, basis)]
    pivot = next((i for i, x in enumerate(reduced) if x), None)
    if pivot is None:
        return False
    inverse = pow(reduced[pivot], PRIME - 2, PRIME)
    normalized = [(x * inverse) % PRIME for x in reduced]
    echelon.append((pivot, normalized))
    return True


def pivot_columns_and_determinant(rows):
    work = [[x % PRIME for x in row] for row in rows]
    pivots = []
    rank = 0
    for col in range(24):
        found = next((r for r in range(rank, len(work)) if work[r][col]), None)
        if found is None:
            continue
        work[rank], work[found] = work[found], work[rank]
        inv = pow(work[rank][col], PRIME - 2, PRIME)
        for r in range(rank + 1, len(work)):
            factor = work[r][col] * inv % PRIME
            if factor:
                work[r] = [(x - factor * y) % PRIME for x, y in zip(work[r], work[rank])]
        pivots.append(col)
        rank += 1
        if rank == len(work):
            break
    assert rank == len(rows)
    minor = [[row[col] % PRIME for col in pivots] for row in rows]
    determinant = 1
    for col in range(rank):
        found = next((r for r in range(col, rank) if minor[r][col]), None)
        assert found is not None
        if found != col:
            minor[col], minor[found] = minor[found], minor[col]
            determinant = -determinant
        pivot = minor[col][col]
        determinant = determinant * pivot % PRIME
        inv = pow(pivot, PRIME - 2, PRIME)
        for r in range(col + 1, rank):
            factor = minor[r][col] * inv % PRIME
            if factor:
                minor[r] = [(x - factor * y) % PRIME for x, y in zip(minor[r], minor[col])]
    assert determinant % PRIME
    return pivots, determinant % PRIME


def main():
    assert hashlib.sha256(SOURCE.read_bytes()).hexdigest() == LAYOUT['sha256']
    with SOURCE.open('rb') as stream:
        stream.seek(8 + 2 * 1024 * 8)
        gamma = [permutation(stream.read(1024)) for _ in range(11)]
    identity = [(i, 1) for i in range(32)]
    results = []
    for grade, target in TARGET.items():
        forms = list(combinations(range(11), grade))
        rng = random.Random(20261030 + grade)
        form_cache = {}
        echelon = []
        witnesses = []
        attempted = 0
        while len(echelon) < target and attempted < 20000:
            attempted += 1
            axes = forms[rng.randrange(len(forms))]
            if axes not in form_cache:
                action = identity
                for axis in axes:
                    right = gamma[axis]
                    action = [(action[row][0], action[row][1] * sign) for row, sign in right]
                form_cache[axes] = action
            momentum = rng.randrange(11)
            output_vector = rng.randrange(11)
            input_vector = rng.randrange(11)
            spinor_input = rng.randrange(32)
            actions = [form_cache[axes], gamma[momentum], gamma[output_vector], gamma[input_vector]]
            output_rows = set()
            for order in ORDERS:
                spin = spinor_input
                for factor in reversed(order):
                    spin = actions[factor][spin][0]
                output_rows.add(spin)
            for spinor_output in sorted(output_rows):
                row = evaluation(actions, spinor_input, spinor_output)
                if add_row(row, echelon):
                    witnesses.append({'form_axes': list(axes), 'momentum_axis': momentum,
                                      'output_vector_axis': output_vector,
                                      'input_vector_axis': input_vector,
                                      'spinor_input': spinor_input,
                                      'spinor_output': spinor_output,
                                      'evaluation': row})
                    if len(echelon) == target:
                        break
        assert len(echelon) == target, (grade, len(echelon), attempted)
        selected, determinant = pivot_columns_and_determinant([w['evaluation'] for w in witnesses])
        results.append({'charge_form_degree': grade,
                        'character_upper_bound': target,
                        'exact_modular_lower_rank': len(echelon),
                        'sampled_form_vector_spinor_inputs': attempted,
                        'selected_product_orders': [list(ORDERS[i]) for i in selected],
                        'selected_product_order_indices': selected,
                        'minor_determinant_mod_65521': determinant,
                        'minor_rows': witnesses})
    receipt = {'schema': 'offshell11-p04-complete-degree1-clifford-intertwiner-basis-v1',
               'input_sha256': LAYOUT['sha256'],
               'factor_order': ['charge form Clifford word', 'momentum vector', 'output vector', 'input vector'],
               'candidate_orders': [list(x) for x in ORDERS],
               'prime': PRIME,
               'argument': 'Each Clifford product order is Spin-equivariant. The nonzero sampled minors give 10,13,14 independent maps. The independently computed character dimensions are 10,13,14, so the selected maps are complete in the stated degree-one Hom spaces.',
               'results': results,
               'scope': 'complexified Lorentz-equivariant coefficient maps on the unconstrained 352-vector-spinor field; input-gauge descent and output-gauge quotient relations are separate'}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(json.dumps([{'grade': x['charge_form_degree'], 'rank': x['exact_modular_lower_rank'],
                       'attempted': x['sampled_form_vector_spinor_inputs'],
                       'determinant': x['minor_determinant_mod_65521']} for x in results], sort_keys=True))


if __name__ == '__main__':
    main()
