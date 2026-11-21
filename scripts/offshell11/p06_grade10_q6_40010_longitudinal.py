#!/usr/bin/env python3
"""Exact grade10 q6 theta22 40010 E3 longitudinal and cyclic source."""
from __future__ import annotations

import hashlib
import json
import math
import struct
from collections import Counter, defaultdict
from pathlib import Path

from p06_grade16_q3_theta22_20100_cyclic import to_cuda
from p06_grade18_q4_20010_longitudinal_export import fifth
from p06_psi_gamma_traceless_highest import source_step

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
FIELD = P06 / 'actual-image-curvature-fourform-grade10-q6-theta22-40010-field-pairing-preflight.json'
HIGHEST = P06 / 'actual-image-curvature-fourform-grade10-q6-theta22-40010-highest.bin'
PAYLOAD = P06 / 'actual-image-curvature-fourform-grade10-q6-theta22-40010-longitudinal.bin'
OUT = P06 / 'actual-image-curvature-fourform-grade10-q6-theta22-40010-longitudinal.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    field = json.loads(FIELD.read_text())
    assert field['passed'] and field['physical_z5_B_opposite_invariant_pairing'] == '2352'
    data = HIGHEST.read_bytes()
    assert data[:8] == b'P06G10H1'
    count = struct.unpack_from('<I', data, 8)[0]
    assert count == 34 and len(data) == 12 + 12 * count
    seed = dict(struct.unpack_from('<Iq', data, 12 + 12 * i) for i in range(count))
    assert all(not source_step(seed, root, True) for root in range(5))
    paths = [tuple(path) for path in field['final_paths']]
    coefficients = field['integer_path_coefficients']
    assert len(paths) == len(coefficients) == field['final_path_count'] == 182
    assert all(len(path) == 22 for path in paths)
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
    assert target and all(mask.bit_count() == 22 for mask in target)
    assert all(not source_step(target, root, True) for root in range(4))
    assert not fifth(target, source_step)
    divisor = math.gcd(*target.values())
    target = {mask: value // divisor for mask, value in target.items()}
    formal, phases = to_cuda(target)
    assert phases == [-1] and all(mask.bit_count() == 10 for mask in formal)
    PAYLOAD.write_bytes(b'P06PSGH1' + struct.pack('<I', len(formal)) +
                        b''.join(struct.pack('<Iq', mask, value)
                                 for mask, value in sorted(formal.items())))
    first = next(index for index, value in enumerate(coefficients) if value)
    mutant = seed
    for root in paths[first]:
        mutant = source_step(mutant, root, False)
    assert mutant
    report = {
        'schema': 'p06-grade10-q6-theta22-40010-longitudinal-v1',
        'passed': True,
        'source_domain': 'H5(V) tensor Lambda3(V), then U composed with i_p',
        'field_pairing': field['physical_z5_B_opposite_invariant_pairing'],
        'field_receipt_sha256': sha(FIELD),
        'highest_payload_sha256': sha(HIGHEST),
        'D5_paths': len(paths),
        'path_support_max': max_path_support,
        'D5_source_support': len(target),
        'D5_source_divisor': divisor,
        'formal_degree': 10,
        'cyclic_phase': phases,
        'payload': str(PAYLOAD.relative_to(ROOT)),
        'payload_sha256': sha(PAYLOAD),
        'one_path_coefficient_mutation_changed_cells': len(mutant),
        'scope': ('One correctly typed strict regular E3 q6 40010 source '
                  'and cyclic target. The physical field pairing is nonzero; '
                  'common null A prime jet, Fhat, C_sigma and the remaining '
                  'grade10 channels are untested.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT), len(target), divisor, phases)


if __name__ == '__main__':
    main()
