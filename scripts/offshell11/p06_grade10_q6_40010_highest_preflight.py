#!/usr/bin/env python3
"""Bounded B5 theta22 and E3 field highest preflight for grade10 q6."""
from __future__ import annotations

import hashlib
import itertools
import json
import math
import struct
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
sys.path.insert(0, str(ROOT / 'scripts/offshell11'))
from generate_level18_direct_kernels import (PRIME, half_groups, highest,
    primitive_integer_nullspace, sparse_echelon, weight_basis)
from p06_grade18_hook_highest_seeds import coefficient
from p06_grade18_q4_20010_longitudinal_export import V, field_step
from p06_psi_gamma_traceless_highest import source_step

P06 = ROOT / 'docs/11d-offshell-work/P06'
OUT = P06 / 'actual-image-curvature-fourform-grade10-q6-theta22-40010-highest-preflight.json'
SEED = P06 / 'actual-image-curvature-fourform-grade10-q6-theta22-40010-highest.bin'
TARGET = (5, 1, 1, 1, 0)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def theta_highest() -> dict:
    left, right = half_groups(0), half_groups(16)
    columns = weight_basis(10, highest('40010'), left, right)
    rows = {}
    for col, mask in enumerate(columns):
        for root in range(5):
            for target, value in source_step({mask: 1}, root, True).items():
                rows.setdefault((root, target), {})[col] = value
    matrix = list(rows.values())
    pivots, _ = sparse_echelon(matrix, len(columns), PRIME)
    _, vectors = primitive_integer_nullspace(matrix, len(columns), pivots, PRIME)
    assert len(columns) == 46 and len(pivots) == 45 and len(vectors) == 1
    theta10 = {mask: value for mask, value in zip(columns, vectors[0]) if value}
    assert all(not source_step(theta10, root, True) for root in range(5))
    target_basis = weight_basis(22, highest('40010'), left, right)
    theta22 = {mask: value for mask in target_basis
               if (value := coefficient(mask, theta10, 6))}
    divisor = math.gcd(*theta22.values())
    theta22 = {mask: value // divisor for mask, value in theta22.items()}
    assert theta22 and all(not source_step(theta22, root, True) for root in range(5))
    SEED.write_bytes(b'P06G10H1' + struct.pack('<I', len(theta22)) +
                     b''.join(struct.pack('<Iq', mask, value)
                              for mask, value in sorted(theta22.items())))
    return {'theta10_weight_columns': len(columns),
            'theta10_raising_rows': len(rows),
            'theta10_raising_rank': len(pivots),
            'theta10_highest_support': len(theta10),
            'theta22_weight_columns': len(target_basis),
            'theta22_highest_support': len(theta22),
            'theta22_L6_divisor': divisor,
            'theta22_highest_payload': str(SEED.relative_to(ROOT)),
            'theta22_highest_sha256': sha(SEED)}


def field_highest() -> dict:
    weights = {value: tuple((1 if value > 0 else -1 if value < 0 else 0)
                            if abs(value) == i + 1 else 0 for i in range(5))
               for value in V}
    columns = []
    for sym in itertools.combinations_with_replacement(range(11), 5):
        sym_weight = tuple(sum(weights[V[i]][j] for i in sym) for j in range(5))
        for wedge in itertools.combinations(range(11), 3):
            total = tuple(sym_weight[j] + sum(weights[V[i]][j] for i in wedge)
                          for j in range(5))
            if total == TARGET:
                columns.append((sym, wedge))
    rows = {}
    for col, monomial in enumerate(columns):
        for root in range(5):
            for target, value in field_step({monomial: 1}, root, True).items():
                rows.setdefault((root, target), {})[col] = value
    pivots, _ = sparse_echelon(list(rows.values()), len(columns), PRIME)
    _, vectors = primitive_integer_nullspace(list(rows.values()), len(columns), pivots, PRIME)
    assert len(columns) == 4 and len(pivots) == 3 and len(vectors) == 1
    seed = {key: value for key, value in zip(columns, vectors[0]) if value}
    assert len(seed) == 4 and all(not field_step(seed, root, True) for root in range(5))
    return {'source_domain': 'H5(V) tensor Lambda3(V), then U composed with i_p',
            'field_weight': list(TARGET),
            'field_weight_columns': len(columns),
            'field_raising_rows': len(rows),
            'field_raising_rank': len(pivots),
            'field_highest_seed': [
                {'symmetric_indices': list(sym), 'wedge_indices': list(wedge),
                 'coefficient': value}
                for (sym, wedge), value in sorted(seed.items())],
            'five_B5_raising_checks_zero': True,
            'physical_z5_B_weight_parity_note':
                'The B5 highest weight sum is even, whereas z^5 tensor '
                '(v1 wedge v2 wedge v3) has odd sum. A D5-only lowering path '
                'cannot give the physical pairing; a B5 fifth-root transport '
                'must be included before any longitudinal or selector claim.'}


def main() -> None:
    report = {'schema': 'p06-grade10-q6-theta22-40010-highest-preflight-v1',
              'passed': True, 'theta': theta_highest(), 'field': field_highest(),
              'first_height_candidate': 0,
              'scope': ('Bounded unique h0 source preflight for the grade10 q6 '
                        '40010 channel. Highest seeds are exact; the physical '
                        'Clebsch, longitudinal normalization, common-A prime '
                        'jet, C_sigma and selector are not tested.')}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT), report['theta']['theta22_highest_support'])


if __name__ == '__main__':
    main()
