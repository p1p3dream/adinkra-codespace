#!/usr/bin/env python3
"""Exact Spin9 scalar-line inventory after adjoining one 429 or 4290 hook parent."""

import hashlib
import itertools
import json
from collections import Counter
from pathlib import Path

import direct_splitting_coupled_vector_320_morita_factorized_scalar_v1 as mf
import direct_splitting_coupled_vector_320_morita_lowtype_size_v1 as size
import direct_splitting_fourform330_d1_320_higher_character as char


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
OUT = ROOT / 'results/direct_splitting_hook_parent_320_20261116/scalar_inventory_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def subtract(first, *others):
    out = Counter(first)
    for other in others:
        out.subtract(other)
    assert all(value >= 0 for value in out.values())
    return +out


def main():
    zero = size.ZERO
    nine_vector_weights = [zero] + [
        tuple(2 * sign if j == i else 0 for j in range(4))
        for i in range(4) for sign in (-1, 1)
    ]
    eleven_vector_weights = nine_vector_weights + [zero, zero]
    v11 = Counter(eleven_vector_weights)
    e11 = size.exterior(eleven_vector_weights, 6)
    assert [sum(c.values()) for c in e11] == [1, 11, 55, 165, 330, 462, 462]
    hooks = {
        '429': subtract(size.convolution(v11, e11[2]), e11[3], e11[1]),
        '4290': subtract(size.convolution(v11, e11[5]), e11[6], e11[4]),
    }
    assert {name: sum(c.values()) for name, c in hooks.items()} == {'429': 429, '4290': 4290}

    ext9 = size.exterior(nine_vector_weights, 4)
    spin16 = Counter(itertools.product((-1, 1), repeat=4))
    symmetric2 = Counter()
    for i, x in enumerate(nine_vector_weights):
        for y in nine_vector_weights[i:]:
            symmetric2[tuple(x[j] + y[j] for j in range(4))] += 1
    symmetric2[zero] -= 1
    physical_even = +symmetric2 + ext9[3]
    physical_odd = subtract(size.convolution(Counter(nine_vector_weights), spin16), spin16)
    assert sum(physical_even.values()) == 128
    assert sum(physical_odd.values()) == 128

    rho, weyl = char.weyl_signed_rho()
    old = json.loads((BASE / 'coupled_vector_320_morita_factorized_scalar_v1.json').read_text())
    radial_receipts = [json.loads((BASE / f'coupled_vector_320_radical_highest_k{k}_v1.json').read_text())
                       for k in range(17)]
    assert all(r['passed'] and r['radical_degree'] == k for k, r in enumerate(radial_receipts))
    results = {}
    for name, hook in hooks.items():
        physical_pairings = {
            'metric_stf44': char.multiplicity(hook, rho, weyl, (4, 0, 0, 0)),
            'threeform84': char.multiplicity(hook, rho, weyl, (2, 2, 2, 0)),
        }
        assert physical_pairings == ({'metric_stf44': 2, 'threeform84': 0}
                                     if name == '429' else
                                     {'metric_stf44': 0, 'threeform84': 2})
        factors = {
            'even': mf.decompose(size.convolution(hook, physical_even), rho, weyl),
            'odd': mf.decompose(size.convolution(hook, physical_odd), rho, weyl),
        }
        by_degree = []
        for k, radial in enumerate(radial_receipts):
            factor = factors['even' if k % 2 == 0 else 'odd']
            matches = []
            for irrep in radial['irreps']:
                weight = tuple(irrep['highest_weight'])
                count = factor.get(weight, 0)
                if count:
                    matches.append([*weight, count])
            by_degree.append({'radical_degree': k,
                              'new_scalar_source_lines': sum(row[-1] for row in matches),
                              'matched_irreps': matches})
        assert all(by_degree[k]['new_scalar_source_lines'] ==
                   by_degree[16-k]['new_scalar_source_lines'] for k in range(17))
        assert by_degree[0]['new_scalar_source_lines'] == 2
        results[name] = {
            'external_irrep_dimension': int(name),
            'radical_degree_zero_physical_pairings': physical_pairings,
            'factor_irrep_counts': {parity: len(decomp) for parity, decomp in factors.items()},
            'new_scalar_source_total': sum(row['new_scalar_source_lines'] for row in by_degree),
            'by_radical_degree': by_degree,
        }
    report = {
        'schema': 'hook-parent-320-scalar-line-inventory-v1',
        'passed': True,
        'old_scalar_source_lines': old['source_scalar_total'],
        'old_scalar_target_rows': old['target_scalar_total'],
        'hook_parent_results': results,
        'method': 'Exact Spin11 hook-character restriction to Spin9, physical 44+84|128 tensoring, B4 Weyl decomposition, and all 17 radical highest inventories',
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in (
            BASE / 'coupled_vector_320_morita_factorized_scalar_v1.json',
            *(BASE / f'coupled_vector_320_radical_highest_k{k}_v1.json' for k in range(17)),
            Path(size.__file__), Path(mf.__file__), Path(char.__file__), Path(__file__))},
        'boundary': 'Representation availability only. No new hook-to-320 coefficient matrix, gauge descent, regular kernel, physical readout, or irreducibility result.',
    }
    assert report['old_scalar_source_lines'] == 393 and report['old_scalar_target_rows'] == 496
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'new_scalar_source_totals': {n: d['new_scalar_source_total'] for n, d in results.items()}}))


if __name__ == '__main__':
    main()
