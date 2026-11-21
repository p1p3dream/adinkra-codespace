#!/usr/bin/env python3
"""Exact raising-matrix export for theta-ten vector-parent scalar/vector9 channels."""

import argparse
import hashlib
import json
import struct
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_sparse_kernel_export as old
import direct_splitting_coupled_vector_320_lowtype_highest_v1 as low

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
CHAR = BASE/'coupled_vector_320_theta10_character_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('k', type=int, choices=(4, 5))
    parser.add_argument('label', choices=('scalar', 'vector9'))
    args = parser.parse_args()
    character = json.loads(CHAR.read_text())
    assert character['passed']
    entry = character['theta10_vector_by_radical_degree'][args.k]
    assert entry['radical_degree'] == args.k
    expected = entry['scalar_copies' if args.label == 'scalar' else 'vector9_copies']
    old.TARGETS.update(low.TARGETS)
    columns, rows = old.rows_for(args.k, args.label)
    stem = f'coupled_vector_320_theta10_sparse_kernel_k{args.k}_{args.label}_v1'
    path = BASE/f'{stem}.bin'
    receipt = BASE/f'{stem}.json'
    assert not path.exists() and not receipt.exists()
    nnz = sum(len(row) for row in rows.values())
    with path.open('wb') as out:
        out.write(struct.pack('<8sIIIQ', old.MAGIC, 1, len(columns), len(rows), nnz))
        for row in rows.values():
            items = sorted(row.items())
            out.write(struct.pack('<I', len(items)))
            for column, value in items:
                out.write(struct.pack('<Ii', column, value))
    report = {
        'schema': 'coupled-vector-320-theta10-sparse-kernel-export-v1',
        'passed': True, 'radical_degree': args.k, 'label': args.label,
        'expected_nullity': expected,
        'weight_columns': len(columns), 'raising_rows': len(rows),
        'nonzero_entries': nnz,
        'binary': str(path.relative_to(ROOT)), 'binary_sha256': sha(path),
        'bindings': {str(p.relative_to(ROOT)): sha(p) for p in
                     (CHAR, Path(old.__file__), Path(low.__file__), Path(__file__))},
        'boundary': 'Exact abstract raising matrix only. Modular rank, exact highest basis, physical vector transport and mixed fourth-order image remain separate.',
    }
    receipt.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(receipt.relative_to(ROOT)), 'sha256': sha(receipt),
                      'width': len(columns), 'rows': len(rows), 'nnz': nnz,
                      'expected_nullity': expected, 'binary_bytes': path.stat().st_size}), flush=True)


if __name__ == '__main__':
    main()
