#!/usr/bin/env python3
"""Identify degree-three old four-form channels not excluded by Fhat parity."""

import gzip
import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
SOURCE = OLD / 'coupled_vector_320_full_scalar_source_k3_v1.json'
PAYLOAD = OLD / 'coupled_vector_320_full_scalar_source_k3_v1.json.gz'
PREVIOUS = BASE / 'hook429_degree02_kernel_scalar_image_zero_v1.json'
OUT = BASE / 'hook429_k3_scalar_image_parity_inventory_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    source = json.loads(SOURCE.read_text())
    previous = json.loads(PREVIOUS.read_text())
    assert source['passed'] and previous['passed']
    assert source['payload_sha256'] == sha(PAYLOAD)
    payload = json.loads(gzip.decompress(PAYLOAD.read_bytes()))
    assert len(payload['blocks']) == 19
    rows = []
    for col, block in enumerate(payload['blocks'], start=20):
        records = block['primitive_coefficients']
        assert len(records) == source['blocks'][col - 20]['scalar_support']
        assert all(len(record[4]) == 3 for record in records)
        kinds = {record[0] for record in records}
        assert len(kinds) == 1
        kind = next(iter(kinds))
        if kind == 'form':
            null_counts = {sum(axis in (9, 10) for axis in record[1])
                           for record in records}
            assert len(null_counts) == 1
            null_count = next(iter(null_counts))
            output_parity = (3 + int(null_count != 1)) % 2
            scalar_image_parity_allowed = output_parity == 1
        else:
            assert kind == 'vector'
            null_count = None
            scalar_image_parity_allowed = False
        rows.append({'old_column': col, 'kind': kind,
                     'abstract_external_null_legs': null_count,
                     'primitive_records': len(records),
                     'scalar_image_parity_allowed': scalar_image_parity_allowed})
    allowed = [row['old_column'] for row in rows
               if row['scalar_image_parity_allowed']]
    assert allowed == [21, 22, 25, 26, 32, 33, 35, 36]
    assert sum(row['kind'] == 'form' for row in rows) == 15
    assert sum(row['kind'] == 'vector' for row in rows) == 4
    report = {
        'schema': 'hook429_k3_scalar_image_parity_inventory_v1',
        'passed': True,
        'radical_degree': 3,
        'total_old_scalar_source_channels': len(rows),
        'fourform_source_channels': 15,
        'vector_source_channels': 4,
        'fourform_parity_allowed_channels': allowed,
        'fourform_parity_allowed_count': len(allowed),
        'channels': rows,
        'proof': 'Every archived degree-three invariant old source is read from the hash-bound compressed payload. One-null external four-form C Gamma4 blocks are diagonal and retain odd radical parity; zero/two-null blocks are mixed and flip odd source parity to even. The sealed scalar Fhat image is odd and preserves parity. Vector columns have no L330 readout. Exactly eight of the nineteen old degree-three source columns are not eliminated by this necessary parity test.',
        'boundary': 'Necessary channel inventory only. It does not assert that any of the eight columns belongs to the coupled projected-constraint kernel, passes C_sigma, has nonzero Fhat overlap, or extends to an off-shell irreducible module. Companion hook degree-three scalar basis and full neighboring bands remain uncomputed.',
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in
                         (SOURCE, PAYLOAD, PREVIOUS, Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'allowed': allowed}))


if __name__ == '__main__':
    main()
