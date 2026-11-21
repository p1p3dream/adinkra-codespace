#!/usr/bin/env python3
"""Complete two-map Clifford basis for each degree-zero gauge lift channel."""
from itertools import combinations
from pathlib import Path
import hashlib
import json

from certify_charge_channel_basis import permutation, product

ROOT = Path(__file__).resolve().parents[2]
LAYOUT = json.loads((ROOT / 'docs/11d-offshell-work/P00/legacy-layouts.json').read_text())['formats']['H1760MJ1']
SOURCE = ROOT / LAYOUT['path']
OUT = ROOT / 'docs/11d-offshell-work/P04/charge-channels-20261030/gauge-lift-basis.json'


def main():
    assert hashlib.sha256(SOURCE.read_bytes()).hexdigest() == LAYOUT['sha256']
    with SOURCE.open('rb') as stream:
        stream.seek(8 + 2 * 1024 * 8)
        gamma = [permutation(stream.read(1024)) for _ in range(11)]
    identity = [(i, 1) for i in range(32)]
    records = []
    for grade in (1, 2, 5):
        inside = outside = checked_spinor_entries = 0
        for axes in combinations(range(11), grade):
            form_action = identity
            for axis in axes:
                form_action = product(form_action, gamma[axis])
            for vector_axis in range(11):
                left = product(form_action, gamma[vector_axis])
                right = product(gamma[vector_axis], form_action)
                sign = (-1) ** (grade - (vector_axis in axes))
                assert all(right[col][0] == left[col][0] and
                           right[col][1] == sign * left[col][1] for col in range(32))
                checked_spinor_entries += 32
                if vector_axis in axes:
                    inside += 1
                else:
                    outside += 1
        assert inside and outside
        records.append({'charge_form_degree': grade,
                        'maps': ['c(A)c(v)', 'c(v)c(A)'],
                        'inside_form_vector_cases': inside,
                        'outside_form_vector_cases': outside,
                        'checked_spinor_entries': checked_spinor_entries,
                        'independence': 'inside and outside cases have opposite right-versus-left signs, while every Clifford word is invertible'})
    receipt = {'schema': 'offshell11-p04-gauge-lift-basis-v1',
               'input_sha256': LAYOUT['sha256'],
               'coefficient_field': 'Q in the frozen internal Clifford basis; complex Spin(11) covariance',
               'construction': 'Clifford multiplication on Lambda^r(V) tensor V tensor S to S, with the metric used to identify vector and covector arguments',
               'character_upper_bound_per_grade': 2,
               'records': records,
               'scope': 'complete degree-zero Lorentz-equivariant gauge-lift Hom spaces for charge grades 1,2,5; not the full degree-one 37-map operator basis or physical real-source bridge'}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'grades': [r['charge_form_degree'] for r in records],
                      'checked_spinor_entries': sum(r['checked_spinor_entries'] for r in records),
                      'maps_per_grade': 2}, sort_keys=True))


if __name__ == '__main__':
    main()
