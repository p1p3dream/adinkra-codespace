#!/usr/bin/env python3
"""Explicit two-line Spin9 scalar basis in H429 tensor physical STF44."""

import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import direct_splitting_coupled_vector_320_morita_source_scalar_n0_v1 as source0


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
INVENTORY = BASE / 'scalar_inventory_v1.json'
OUT = BASE / 'hook429_k0_scalar_basis_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def line(null_axis):
    # Chevalley vector metric: g_{i,8-i}=1 except g_{4,4}=2.
    def inverse_metric(i, j):
        return Fraction(1, 2) if i == j == 4 else Fraction(int(j == 8 - i))

    out = defaultdict(Fraction)
    for k in range(9):
        for ell in range(k, 9):
            physical = (k, ell)
            for i in range(9):
                for j in range(9):
                    coefficient = (
                        (inverse_metric(i, k) * inverse_metric(j, ell) +
                         inverse_metric(i, ell) * inverse_metric(j, k)) / 2
                        - inverse_metric(i, j) * inverse_metric(k, ell) / 9
                    )
                    if coefficient:
                        out[(i, j, null_axis, *physical)] += coefficient * (2 if k < ell else 1)
    return {key: value for key, value in out.items() if value}


def raising_residual(basis):
    totals = [defaultdict(Fraction) for _ in range(4)]
    for (i, j, null_axis, k, ell), coefficient in basis.items():
        for root in range(4):
            for (new_i,), value in source0.external_roots('vector', (i,), root):
                totals[root][(new_i, j, null_axis, k, ell)] += coefficient * value
            for moved, value in source0.external_roots('form', (j, null_axis), root):
                totals[root][(i, moved[0], moved[1], k, ell)] += coefficient * value
            for moved, value in source0.physical_roots('44', (k, ell), root):
                totals[root][(i, j, null_axis, *moved)] += coefficient * value
    return [{key: value for key, value in residual.items() if value}
            for residual in totals]


def main():
    inventory = json.loads(INVENTORY.read_text())
    assert inventory['passed']
    assert inventory['hook_parent_results']['429']['radical_degree_zero_physical_pairings'] == {
        'metric_stf44': 2, 'threeform84': 0}
    lines = [line(9), line(10)]
    metric = lambda i, j: Fraction(2) if i == j == 4 else Fraction(int(j == 8 - i))
    metric_invariance_checks = 0
    for root in range(4):
        for i in range(9):
            for j in range(9):
                left = sum(value * metric(moved[0], j)
                           for moved, value in source0.external_roots('vector', (i,), root))
                right = sum(value * metric(i, moved[0])
                            for moved, value in source0.external_roots('vector', (j,), root))
                assert left + right == 0
                metric_invariance_checks += 1
    checks = []
    for null_axis, basis in zip((9, 10), lines):
        assert all(source0.weight((i, j, null_axis)) == tuple(-x for x in source0.weight((k, ell)))
                   for i, j, _, k, ell in basis)
        for k in range(9):
            for ell in range(k, 9):
                assert sum(metric(i, 8-i) * basis.get((i, 8-i, null_axis, k, ell), 0)
                           for i in range(9)) == 0
        for i in range(9):
            for j in range(9):
                for k in range(9):
                    for ell in range(k, 9):
                        assert basis.get((i, j, null_axis, k, ell), 0) == basis.get((j, i, null_axis, k, ell), 0)
                assert sum(metric(k, ell) *
                           basis.get((i, j, null_axis, k, ell), 0)
                           for k in range(9) for ell in range(k, 9)) == 0
        residual = raising_residual(basis)
        assert all(not r for r in residual), [len(r) for r in residual]
        checks.append({'null_axis': null_axis, 'support': len(basis),
                       'spin9_raising_residuals': [len(r) for r in residual],
                       'hook_young_wedge_zero': True,
                       'hook_metric_trace_zero': True,
                       'physical_stf_trace_zero': True})
    mutated = dict(lines[0])
    first = next(iter(mutated))
    mutated[first] += 1
    assert any(raising_residual(mutated))
    report = {
        'schema': 'hook429-k0-scalar-source-basis-v1',
        'passed': True,
        'basis': [[[list(key), value.numerator, value.denominator]
                   for key, value in sorted(basis.items())] for basis in lines],
        'checks': checks,
        'basis_dimension': 2,
        'vector_metric_invariance_checks': metric_invariance_checks,
        'mutation_detected': True,
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in
                         (INVENTORY, Path(source0.__file__), Path(__file__))},
        'boundary': 'Complete abstract radical-degree-zero scalar source basis for H429 tensor physical STF44. No physical-frame normalization or hook-to-320 operator entries.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'support_sizes': [len(x) for x in lines]}))


if __name__ == '__main__':
    main()
