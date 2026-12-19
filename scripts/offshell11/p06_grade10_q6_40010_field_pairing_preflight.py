#!/usr/bin/env python3
"""Exact B5 path preflight from 40010 field highest to z^5 tensor B."""
from __future__ import annotations

import hashlib
import itertools
import json
import math
from pathlib import Path

from p06_grade18_q4_20010_longitudinal_export import (
    field_combine, field_pair, field_step, fifth)
from p06_grade20_q3_20100_pbw_paths import independent
from p06_grade20_q3_20100_longitudinal_export import rank_kernel

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
SOURCE = P06 / 'actual-image-curvature-fourform-grade10-q6-theta22-40010-highest-preflight.json'
OUT = P06 / 'actual-image-curvature-fourform-grade10-q6-theta22-40010-field-pairing-preflight.json'
TARGET = (4, 4, 4, 5, 5)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    source = json.loads(SOURCE.read_text())
    assert source['passed']
    highest = {
        (tuple(item['symmetric_indices']), tuple(item['wedge_indices'])):
        item['coefficient'] for item in source['field']['field_highest_seed']}
    assert all(not field_step(highest, root, True) for root in range(5))
    states = {(0,) * 5: [((), highest)]}
    profile = []
    for depth in range(1, sum(TARGET) + 1):
        for counts in itertools.product(*(range(x + 1) for x in TARGET)):
            if sum(counts) != depth:
                continue
            pivots, accepted = {}, []
            for root in range(5):
                if not counts[root]:
                    continue
                prior = list(counts)
                prior[root] -= 1
                for path, state in states.get(tuple(prior), []):
                    lowered = field_step(state, root, False)
                    if lowered and independent(lowered, pivots):
                        accepted.append((path + (root,), lowered))
            if accepted:
                states[counts] = accepted
        profile.append(sum(len(value) for key, value in states.items()
                           if sum(key) == depth))
        print(depth, profile[-1], flush=True)
    final = states[TARGET]
    print('final paths', len(final), flush=True)
    images = [[field_step(state, root, True) for _, state in final]
              for root in range(4)]
    images.append([fifth(state, field_step) for _, state in final])
    pivots, rows = {}, []
    for block in images:
        for key in sorted(set().union(*(set(state) for state in block))):
            row = [state.get(key, 0) for state in block]
            if independent({i: value for i, value in enumerate(row) if value}, pivots):
                rows.append(row)
    rank, kernel = rank_kernel(rows, len(final))
    assert rank == len(final) - 1 and len(kernel) == 1
    denominator = math.lcm(*(x.denominator for x in kernel[0]))
    coefficients = [int(x * denominator) for x in kernel[0]]
    divisor = math.gcd(*coefficients)
    coefficients = [x // divisor for x in coefficients]
    field = field_combine([state for _, state in final], coefficients)
    assert field and all(not field_step(field, root, True) for root in range(4))
    assert not fifth(field, field_step)
    physical = ((5, 5, 5, 5, 5), (0, 1, 2))
    coordinate = field.get(physical, 0)
    pairing, hits = field_pair(field, physical)
    report = {
        'schema': 'p06-grade10-q6-40010-field-pairing-preflight-v1',
        'passed': True,
        'source_highest_sha256': sha(SOURCE),
        'B5_lowering_counts_to_physical_weight': list(TARGET),
        'path_profile': profile,
        'final_path_count': len(final),
        'final_paths': [list(path) for path, _ in final],
        'D5_raising_rank': rank,
        'integer_path_coefficients': coefficients,
        'field_descendant_support': len(field),
        'physical_z5_B_coordinate': coordinate,
        'physical_z5_B_opposite_invariant_pairing': str(pairing),
        'pairing_hits': hits,
        'scope': ('Exact field-domain path and invariant-pairing preflight only. '
                  'The theta22 descendant, cyclic GPU source, common null jet, '
                  'Fhat and selector remain untested.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT), len(final), coordinate, pairing)


if __name__ == '__main__':
    main()
