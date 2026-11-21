#!/usr/bin/env python3
"""Reconstruct both archived degree-three kernel scalars from all-line bases."""

import collections
import gzip
import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
NEW = BASE / 'coupled_vector_320_full_scalar_source_k3_v1.json'
OLD = BASE / 'coupled_vector_320_fk_degree3_scalar_kernel_basis_v1.json'
OUT = BASE / 'coupled_vector_320_full_scalar_source_k3_audit_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def payload(report):
    return json.loads(gzip.decompress((ROOT / report['payload_path']).read_bytes()))


def main():
    new = json.loads(NEW.read_text())
    old = json.loads(OLD.read_text())
    assert new['passed'] and old['passed']
    source = payload(new)['blocks']
    archive = payload(old)['blocks']
    checks = []
    offset = 0
    for block, previous in enumerate(old['blocks']):
        coeffs = previous['highest_source_coefficients']
        scalar = collections.defaultdict(Fraction)
        old_scale = Fraction(previous['invariant_pairing_denominator'],
                             previous['primitive_gcd'])
        for j, coefficient in enumerate(coeffs):
            if not coefficient:
                continue
            current = new['blocks'][offset + j]
            vector = source[offset + j]
            assert current['radical_irrep_index'] == block
            assert current['factor_line_index'] == j
            scale = Fraction(current['invariant_pairing_denominator'],
                             current['primitive_gcd'])
            factor = coefficient * old_scale / scale
            for *key, value in vector['primitive_coefficients']:
                canonical = (key[0], tuple(key[1]), key[2], key[3],
                             tuple(key[4]))
                scalar[canonical] += factor * value
        actual = {key: value for key, value in scalar.items() if value}
        expected = {(kind, tuple(axes), vector, spinor, tuple(radical)): value
                    for kind, axes, vector, spinor, radical, value
                    in archive[block]['primitive_coefficients']}
        assert actual == expected
        checks.append({'radical_irrep_index': block,
                       'archived_support': len(expected),
                       'reconstructed_support': len(actual),
                       'exact_cell_mismatches': 0})
        offset += len(coeffs)
    assert offset == len(source) == 19
    report = {'schema': 'coupled-vector-320-full-scalar-source-k3-audit-v1',
              'passed': True, 'checks': checks,
              'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                               (NEW, ROOT / new['payload_path'], OLD,
                                ROOT / old['payload_path'], Path(__file__))},
              'boundary': 'Full cellwise exact reconstruction of two prior degree-three kernel scalars from the nineteen one-hot invariant source lines. No full DVR or physical-image inference.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'checks': checks}))


if __name__ == '__main__':
    main()
