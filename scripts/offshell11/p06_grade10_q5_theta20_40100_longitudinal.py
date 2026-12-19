#!/usr/bin/env python3
"""Grade10 q5 theta20 40100 E3 descendant from an exact B5 highest seed."""
from __future__ import annotations

import hashlib
import json
import math
import struct
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
from generate_level18_direct_kernels import (
    PRIME, half_groups, highest, primitive_integer_nullspace,
    sparse_echelon, weight_basis)
from p06_grade12_cyclic_generic import to_cuda
from p06_grade18_hook_highest_seeds import coefficient
from p06_grade18_q4_20010_longitudinal_export import fifth
from p06_psi_gamma_traceless_highest import source_step

P06 = ROOT / 'docs/11d-offshell-work/P06'
FIELD = P06 / 'actual-image-curvature-fourform-grade12-q5-theta22-40100-aux-field-seed.json'
PAYLOAD = P06 / 'actual-image-curvature-fourform-grade10-q5-theta20-40100-longitudinal.bin'
POSITIVE = P06 / 'actual-image-curvature-fourform-grade10-q5-theta20-40100-positive-D5.bin'
OUT = P06 / 'actual-image-curvature-fourform-grade10-q5-theta20-40100-longitudinal.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def theta20_highest() -> tuple[dict[int, int], int, int]:
    left, right = half_groups(0), half_groups(16)
    columns = weight_basis(10, highest('40100'), left, right)
    rows = {}
    for col, mask in enumerate(columns):
        for root in range(5):
            for target, value in source_step({mask: 1}, root, True).items():
                rows.setdefault((root, target), {})[col] = value
    matrix = list(rows.values())
    pivots, _ = sparse_echelon(matrix, len(columns), PRIME)
    _, vectors = primitive_integer_nullspace(matrix, len(columns), pivots, PRIME)
    assert len(columns) == 70 and len(pivots) == 69 and len(vectors) == 1
    theta10 = {mask: value for mask, value in zip(columns, vectors[0]) if value}
    assert all(not source_step(theta10, root, True) for root in range(5))
    target_basis = weight_basis(20, highest('40100'), left, right)
    theta20 = {mask: value for mask in target_basis
               if (value := coefficient(mask, theta10, 5))}
    divisor = math.gcd(*theta20.values())
    theta20 = {mask: value // divisor for mask, value in theta20.items()}
    assert theta20 and all(not source_step(theta20, root, True) for root in range(5))
    return theta20, len(columns), divisor


def main() -> None:
    field = json.loads(FIELD.read_text())
    assert field['passed'] and field['opposite_invariant_pairing'] == '1008'
    seed, columns, seed_divisor = theta20_highest()
    paths = [tuple(x) for x in field['field_D5_paths']]
    coefficients = field['field_D5_path_coefficients']
    assert len(paths) == len(coefficients) == 114
    remaining = Counter(path[:depth] for path in paths
                        for depth in range(1, len(path) + 1))
    cache = {(): seed}
    result = defaultdict(int)
    max_path_support = 0
    for index, (path, scale) in enumerate(zip(paths, coefficients)):
        for depth in range(1, len(path) + 1):
            prefix = path[:depth]
            if prefix not in cache:
                cache[prefix] = source_step(cache[prefix[:-1]], prefix[-1], False)
        state = cache[path]
        max_path_support = max(max_path_support, len(state))
        if scale:
            for mask, value in state.items():
                result[mask] += scale * value
        for depth in range(len(path), 0, -1):
            prefix = path[:depth]
            remaining[prefix] -= 1
            if not remaining[prefix]:
                del cache[prefix]
        if index % 10 == 0:
            print(index, len(state), len(result), len(cache), flush=True)
    target = {mask: value for mask, value in result.items() if value}
    assert target and all(mask.bit_count() == 20 for mask in target)
    assert all(not source_step(target, root, True) for root in range(4))
    assert not fifth(target, source_step)
    divisor = math.gcd(*target.values())
    target = {mask: value // divisor for mask, value in target.items()}
    POSITIVE.write_bytes(b'P06G10L1' + struct.pack('<I', len(target)) +
                         b''.join(struct.pack('<Iq', mask, value)
                                  for mask, value in sorted(target.items())))
    formal, phases = to_cuda(target, 20)
    assert phases == [-1] and all(mask.bit_count() == 12 for mask in formal)
    PAYLOAD.write_bytes(b'P06PSGH1' + struct.pack('<I', len(formal)) +
                        b''.join(struct.pack('<Iq', mask, value)
                                 for mask, value in sorted(formal.items())))
    report = {
        'schema': 'p06-grade10-q5-theta20-40100-longitudinal-v1',
        'passed': True,
        'source_domain': 'H4(V) tensor Lambda3(V), then U composed with i_p',
        'field_pairing': field['opposite_invariant_pairing'],
        'field_receipt_sha256': sha(FIELD),
        'theta10_weight_columns': columns,
        'theta20_highest_support': len(seed),
        'theta20_L5_divisor': seed_divisor,
        'D5_paths': len(paths),
        'path_support_max': max_path_support,
        'D5_source_support': len(target),
        'D5_source_divisor': divisor,
        'positive_D5': str(POSITIVE.relative_to(ROOT)),
        'positive_D5_sha256': sha(POSITIVE),
        'formal_degree': 12,
        'cyclic_phase': phases,
        'payload': str(PAYLOAD.relative_to(ROOT)),
        'payload_sha256': sha(PAYLOAD),
        'scope': ('One correctly typed strict regular E3 q5 theta20 '
                  '40100 source and cyclic payload. Common null jet, '
                  'Fhat, C_sigma and other grade10 channels untested.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT), len(target), divisor, phases)


if __name__ == '__main__':
    main()
