#!/usr/bin/env python3
"""Count theta8 channels capable of touching the two mixed selected defects."""

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
CHAR = BASE/'theta8_preflight.json'
SUPPORT = [BASE/f'coupled_vector_320_transverse_third_s{power}_structural_support_v1.json'
           for power in (1, 2)]
OUT = BASE/'coupled_vector_320_transverse_third_s12_reduced_inventory_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    character = json.loads(CHAR.read_text())['theta8_source_by_radical_degree']
    results = {}
    for power, path in zip((1, 2), SUPPORT):
        support = json.loads(path.read_text())
        assert support['passed']
        grades = range(1, 6) if power == 1 else range(3, 7)
        rows = []
        naive = eligible = 0
        for k in grades:
            counts = character[k]
            naive += counts['physical_total']
            permitted = []
            for label in ('36', '84', '126'):
                if support['possible_residual_coordinates'][str(k)][label]:
                    permitted.append(label)
                    eligible += counts[label]*(2 if label == '84' else 1)
            rows.append({'source_radical_degree': k,
                         'operator_permitted_external_types': permitted})
        results[f's^{power}'] = {'naive_source_channels': naive,
                                'operator_eligible_source_channels': eligible,
                                'reduction': naive-eligible,
                                'grades': rows}
    assert results['s^1']['naive_source_channels'] == 227
    assert results['s^2']['naive_source_channels'] == 212
    assert results['s^1']['operator_eligible_source_channels'] == 111
    assert results['s^2']['operator_eligible_source_channels'] == 104
    report = {
        'schema': 'direct-splitting-coupled-vector-320-transverse-third-s12-reduced-inventory-v1',
        'passed': True,
        'results': results,
        'bindings': {str(p.relative_to(ROOT)): sha(p)
                     for p in (CHAR, *SUPPORT, Path(__file__))},
        'boundary': ('Exact external-action support exclusion on the existing '
                     'selected defect coordinates. It halves the expensive '
                     'physical image screen but does not prove any eligible '
                     'channel is independent or that excluded channels '
                     'cannot create off-support spill.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'eligible': {key: value['operator_eligible_source_channels']
                                   for key, value in results.items()}}))


if __name__ == '__main__':
    main()
