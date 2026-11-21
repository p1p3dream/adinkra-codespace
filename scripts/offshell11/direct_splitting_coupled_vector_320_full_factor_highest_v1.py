#!/usr/bin/env python3
"""Complete exact highest-vector bases for the four Morita scalar factor spaces."""

import hashlib
import json
from pathlib import Path

import direct_splitting_coupled_vector_320_even_factor_degree4_highest_v1 as even
import direct_splitting_coupled_vector_320_odd_factor_degree5_new_highest_v1 as odd

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
FACTORS = BASE / 'coupled_vector_320_morita_factorized_scalar_v1.json'
GAMMA = BASE / 'coupled_vector_320_abstract_spin9_gamma_v1.json'
PARTIAL = BASE / 'coupled_vector_320_full_factor_highest_v1.partial.json'
OUT = BASE / 'coupled_vector_320_full_factor_highest_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save_partial(report):
    temporary = PARTIAL.with_suffix('.json.tmp')
    temporary.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    temporary.replace(PARTIAL)


def main():
    factors = json.loads(FACTORS.read_text())
    gamma_receipt = json.loads(GAMMA.read_text())
    assert factors['passed'] and gamma_receipt['passed']
    gamma = [[[0 for _ in range(16)] for _ in range(16)] for _ in range(9)]
    for v, a, b, value in gamma_receipt['nonzero_gamma_entries']:
        gamma[v][b][a] = value
    specs = {
        'source_external_physical_even': lambda weight, count: even.source_solve(weight, count),
        'source_external_physical_odd': lambda weight, count: odd.source_solve(weight, count, gamma),
        'target_external_physical_even': lambda weight, count: odd.target_solve(weight, count, gamma),
        'target_external_physical_odd': lambda weight, count: even.target_solve(weight, count, gamma),
    }
    input_hashes = {str(p.relative_to(ROOT)): sha(p) for p in
                    (FACTORS, GAMMA, Path(even.__file__), Path(odd.__file__),
                     Path(__file__))}
    if PARTIAL.exists():
        partial = json.loads(PARTIAL.read_text())
        assert partial['schema'] == 'coupled-vector-320-full-factor-highest-partial-v1'
        assert partial['input_sha256'] == input_hashes
        done = partial['factors']
    else:
        done = {name: {} for name in specs}
    expected_total = 0
    for name, solver in specs.items():
        expected = {tuple(row[:4]): row[4] for row in
                    factors['factor_decompositions'][name]}
        expected_total += len(expected)
        for weight, count in sorted(expected.items()):
            key = ','.join(map(str, weight))
            if key in done[name]:
                assert done[name][key]['highest_lines'] == count
                continue
            result = solver(weight, count)
            assert result['highest_lines'] == count
            done[name][key] = result
            save_partial({
                'schema': 'coupled-vector-320-full-factor-highest-partial-v1',
                'passed': False,
                'factors': done,
                'completed_irrep_blocks': sum(len(x) for x in done.values()),
                'expected_irrep_blocks': sum(len(x) for x in
                                             factors['factor_decompositions'].values()),
                'input_sha256': input_hashes,
                'boundary': 'Incomplete checkpoint. Do not use as a complete factor basis.'
            })
            print(json.dumps({'factor': name, 'weight': weight,
                              'highest_lines': count,
                              'ambient_columns': result['ambient_columns'],
                              'completed': sum(len(x) for x in done.values()),
                              'expected': expected_total}), flush=True)
    assert sum(len(x) for x in done.values()) == expected_total
    report = {
        'schema': 'coupled-vector-320-full-factor-highest-v1',
        'passed': True,
        'factors': done,
        'completed_irrep_blocks': expected_total,
        'expected_irrep_blocks': expected_total,
        'factor_highest_line_counts': {name: sum(x['highest_lines'] for x in data.values())
                                       for name, data in done.items()},
        'input_sha256': input_hashes,
        'boundary': 'Complete abstract highest-vector bases for all four external-physical factor spaces. Radical pairings, full invariant scalar vectors, physical-frame operator joins, 496x393 integral DVR matrix, Fhat readout, and odd16 test remain open.'
    }
    temporary = OUT.with_suffix('.json.tmp')
    temporary.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    temporary.replace(OUT)
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'blocks': expected_total,
                      'line_counts': report['factor_highest_line_counts']}), flush=True)


if __name__ == '__main__':
    main()
