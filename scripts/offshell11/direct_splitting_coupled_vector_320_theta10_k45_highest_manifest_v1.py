#!/usr/bin/env python3
"""Compact remote-basis manifest for exact theta-ten vector-parent k4/k5 sources."""

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
CHAR = BASE/'coupled_vector_320_theta10_character_v1.json'
OUT = BASE/'coupled_vector_320_theta10_k45_highest_manifest_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    character = json.loads(CHAR.read_text())
    assert character['passed']
    entries = []
    bindings = [CHAR, Path(__file__)]
    for k in (4, 5):
        for label in ('scalar', 'vector9'):
            path = BASE/f'coupled_vector_320_theta10_highest_k{k}_{label}_v1.json'
            item = json.loads(path.read_text())
            expected = character['theta10_vector_by_radical_degree'][k][
                'scalar_copies' if label == 'scalar' else 'vector9_copies']
            assert item['passed'] and item['radical_degree'] == k
            assert item['external_type'] == label and item['multiplicity'] == expected
            assert item['rank']+item['multiplicity'] == item['weight_columns']
            assert item['exact_raising_residual']['kernel_vectors'] == expected
            assert item['basis_supports'] == [len(seed) for seed in item['basis']]
            entries.append({
                'radical_degree': k, 'external_type': label,
                'path': str(path.relative_to(ROOT)), 'sha256': sha(path),
                'weight_columns': item['weight_columns'],
                'raising_rows': item['raising_rows'], 'rank': item['rank'],
                'multiplicity': expected, 'basis_supports': item['basis_supports'],
                'max_primitive_coefficient': item['max_primitive_coefficient'],
                'crt_modulus': item['crt_modulus'],
                'exact_raising_residual': item['exact_raising_residual'],
            })
            bindings.append(path)
    report = {
        'schema': 'coupled-vector-320-theta10-k45-highest-manifest-v1',
        'passed': True, 'entries': entries,
        'physical_vector_parent_channels': sum((2 if x['external_type'] == 'scalar' else 1)*x['multiplicity'] for x in entries),
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'Exact abstract highest-source inventory only. The large source bases and modular receipts remain on stonkbot; physical vector images and fourth-order closure are separate.',
    }
    assert report['physical_vector_parent_channels'] == 37
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'channels': 37}), flush=True)


if __name__ == '__main__':
    main()
