#!/usr/bin/env python3
"""Exact j3 necessary residual for the displayed theta10/theta12 pair."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

ROOT = Path('results/direct_splitting_fourform330_d1_20261031')


def read(name):
    p = ROOT / name
    return json.loads(p.read_text()), sha256(p.read_bytes()).hexdigest()


def main():
    leading, lead_sha = read('theta10_scalar_j01_rowspace.json')
    corrected, corr_sha = read('theta12_j012_42term_correction_solution.json')
    source = {
        tuple(leading['source_labels'][i]): Fraction(n, d)
        for i, n, d in leading['scalar_j1_normalized_kernel_witness']['support']
    }
    correction = {tuple(label): Fraction(*pair) for label, pair in corrected['correction_support']}
    assert len(source) == 42 and len(correction) == 29
    assert all(x[0] == 3 for x in source if x[0] >= 3)
    assert all(x[0] == 3 and x[2] == '84n' for x in correction if x[0] >= 3)

    bindings = {
        str(ROOT / 'theta10_scalar_j01_rowspace.json'): lead_sha,
        str(ROOT / 'theta12_j012_42term_correction_solution.json'): corr_sha,
    }
    sectors = {}
    for target_type, target_count in [('16', 48), ('128', 68)]:
        residual = [[Fraction(0), Fraction(0)] for _ in range(target_count)]
        leading_count = correction_count = 0
        for (degree, ext, branch, copy), weight in source.items():
            if degree != 3:
                continue
            name = f'theta10_momentum_pullback_k3_{branch}_j3_{target_type}.json'
            data, digest = read(name)
            bindings[str(ROOT / name)] = digest
            column = data['projected_momentum_values_rational_pairs'][copy]
            assert len(column) == target_count
            for row, pair in enumerate(column):
                residual[row][0] += weight * Fraction(*pair[0])
                residual[row][1] += weight * Fraction(*pair[1])
            leading_count += 1
        for (degree, ext, branch, copy), weight in correction.items():
            if degree != 3:
                continue
            name = f'theta12_adjoint_k3_{branch}_j3_{target_type}.json'
            data, digest = read(name)
            bindings[str(ROOT / name)] = digest
            column = data['projected_d0_values_rational_pairs'][copy]
            assert len(column) == target_count
            for row, pair in enumerate(column):
                residual[row][0] += weight * Fraction(*pair[0])
                residual[row][1] += weight * Fraction(*pair[1])
            correction_count += 1
        sectors[target_type] = {
            'target_complex_rows': target_count,
            'leading_k3_terms': leading_count,
            'correction_k3_terms': correction_count,
            'nonzero_rows': [
                [i, [[q.numerator, q.denominator] for q in pair]]
                for i, pair in enumerate(residual) if any(pair)
            ],
            'all_rows': [
                [[q.numerator, q.denominator] for q in pair] for pair in residual
            ],
        }
    out = {
        'schema': 'theta12_j3_42term_spill_v1',
        'passed': True,
        'boundary': 'Exact j3 target projection of the displayed 42-term theta10 source plus displayed 29-term theta12 correction. Nonzero does not exclude a different correction with k4 or altered k3 coefficients. No full first lift.',
        'bindings': bindings,
        'sectors': sectors,
    }
    path = ROOT / 'theta12_j3_42term_spill.json'
    path.write_text(json.dumps(out, sort_keys=True, indent=2) + '\n')
    print(path, sha256(path.read_bytes()).hexdigest())
    for typ, val in sectors.items():
        print(typ, len(val['nonzero_rows']), val['nonzero_rows'][:1])


if __name__ == '__main__':
    main()
