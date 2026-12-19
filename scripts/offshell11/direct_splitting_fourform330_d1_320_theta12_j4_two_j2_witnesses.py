#!/usr/bin/env python3
"""Complete j4 spill of two j2-scalar necessary lift witnesses."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

BASE = Path('results/direct_splitting_fourform330_d1_20261031')


def load(name):
    path = BASE / name
    return json.loads(path.read_text()), sha256(path.read_bytes()).hexdigest()


def q(pair):
    return Fraction(*pair)


def main():
    prior, prior_sha = load('theta10_j2_lift_scalar.json')
    assert prior['passed'] and len(prior['independent_j2_witnesses']) == 2
    bindings = {str(BASE / 'theta10_j2_lift_scalar.json'): prior_sha}
    sectors = {}
    for target in ['16', '128']:
        pair, digest = load(f'theta11_pair_j4_{target}.json')
        bindings[str(BASE / f'theta11_pair_j4_{target}.json')] = digest
        dim = pair['paired_invariant_target_dimension']
        lead_name = f'theta10_momentum_pullback_k4_84n_j4_{target}.json'
        corr_name = f'theta12_adjoint_k4_84n_j4_{target}.json'
        leading, digest = load(lead_name)
        bindings[str(BASE / lead_name)] = digest
        correction, digest = load(corr_name)
        bindings[str(BASE / corr_name)] = digest
        assert len(leading['copies']) == len(correction['copies']) == 32
        answers = []
        for witness in prior['independent_j2_witnesses']:
            output = [[Fraction(0), Fraction(0)] for _ in range(dim)]
            for label, pair_value in witness['leading_source_support']:
                if label[0] != 4:
                    continue
                assert label[2] == '84n'
                column = leading['projected_momentum_values_rational_pairs'][label[3]]
                for row, value in enumerate(column):
                    for component in range(2):
                        output[row][component] += q(pair_value) * q(value[component])
            for label, pair_value in witness['correction_support']:
                if label[0] != 4:
                    continue
                assert label[2] == '84n'
                column = correction['projected_d0_values_rational_pairs'][label[3]]
                for row, value in enumerate(column):
                    for component in range(2):
                        output[row][component] += q(pair_value) * q(value[component])
            answers.append(output)
        sectors[target] = {
            'target_complex_rows': dim,
            'outputs': [
                [[[v.numerator, v.denominator] for v in value] for value in output]
                for output in answers
            ],
            'nonzero_row_counts': [sum(any(v) for v in output) for output in answers],
            'first_nonzero': [
                next(([i, [[v.numerator, v.denominator] for v in value]]
                      for i, value in enumerate(output) if any(value)), None)
                for output in answers
            ],
        }
    flat = []
    for target in ['16', '128']:
        data = sectors[target]['outputs']
        for row in range(sectors[target]['target_complex_rows']):
            for component in range(2):
                flat.append((q(data[0][row][component]), q(data[1][row][component])))
    first = next((i for i, pair in enumerate(flat) if any(pair)), None)
    if first is None:
        rank, minor = 0, None
    else:
        minor = next((
            [first, i, flat[first][0] * flat[i][1] - flat[first][1] * flat[i][0]]
            for i in range(first + 1, len(flat))
            if flat[first][0] * flat[i][1] - flat[first][1] * flat[i][0]
        ), None)
        rank = 2 if minor else 1
    out = {
        'schema': 'theta12_j4_two_j2_witnesses_v1',
        'passed': True,
        'boundary': 'Full invariant j4 target projection of exactly two displayed j2-scalar necessary sources and their displayed j0..3 corrections. A nonzero j4 result does not exclude alternative j0..3 solutions or k5 correction channels. No full first lift.',
        'bindings': bindings,
        'target_complex_rows': 178,
        'two_witness_j4_rank': rank,
        'rank_two_minor': None if minor is None else [minor[0], minor[1],
                                                     [minor[2].numerator, minor[2].denominator]],
        'sectors': sectors,
    }
    path = BASE / 'theta12_j4_two_j2_witnesses.json'
    path.write_text(json.dumps(out, sort_keys=True, indent=2) + '\n')
    print(path, sha256(path.read_bytes()).hexdigest(),
          rank, [sectors[t]['nonzero_row_counts'] for t in ['16', '128']])


if __name__ == '__main__':
    main()
