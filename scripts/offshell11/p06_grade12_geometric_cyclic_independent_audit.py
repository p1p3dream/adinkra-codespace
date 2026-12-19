#!/usr/bin/env python3
"""Independent all-mask direct Lefschetz and cyclic audit of grade12 geometry."""
from __future__ import annotations

import hashlib
import itertools
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
MANIFEST = P06 / 'actual-image-curvature-fourform-grade12-geometric-manifest.json'
GAMMA = ROOT / 'results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin'
OUT = P06 / 'actual-image-curvature-fourform-grade12-geometric-cyclic-independent-audit.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def reverse32(mask: int) -> int:
    return sum(((mask >> bit) & 1) << (31-bit) for bit in range(32))


def phase(a: int) -> int:
    return -1 if (a & 21).bit_count() & 1 else 1


def cyclic_sign(mask: int, degree: int) -> int:
    result = -1 if (degree*(degree-1)//2) & 1 else 1
    for bit in range(32):
        if mask & (1 << bit):
            a = bit if bit < 16 else 31-bit
            metric = 1 if ((a & 21).bit_count() + a.bit_count()) & 1 else -1
            result *= metric
    return result


def wedge(left: int, right: int) -> tuple[int, int]:
    if left & right:
        return 0, 0
    inversions = sum((right & ((1 << bit)-1)).bit_count()
                     for bit in range(32) if left & (1 << bit))
    return (-1 if inversions & 1 else 1), left | right


def main() -> None:
    manifest = json.loads(MANIFEST.read_text())
    assert manifest['passed'] and len(manifest['geometric_calibration_columns']) == 9
    blob = GAMMA.read_bytes()
    assert blob[:8] == b'SQPGATE1'
    gamma = np.frombuffer(blob, dtype='<i2', count=11*32*32, offset=72).astype(np.int64).reshape(11, 32, 32)
    charge = np.zeros((32, 32), dtype=np.int64)
    for bit in range(32):
        charge[bit, 31-bit] = phase(bit)
    matrices = {'00100': 8*gamma[6]@gamma[7]@gamma[8]@(-charge),
                '00010': 8*gamma[0]@gamma[6]@gamma[7]@gamma[8]@(-charge)}
    seeds = {}
    for name, matrix in matrices.items():
        assert np.array_equal(matrix, -matrix.T)
        seeds[name] = {(1<<a)|(1<<b): int(matrix[a,b])
                       for a in range(32) for b in range(a+1,32) if matrix[a,b]}
        assert len(seeds[name]) == 2
    entries = []
    for item in manifest['geometric_calibration_columns']:
        name = item['name']
        k = item['L_power']
        expected_formal = defaultdict(int)
        for seed_mask, seed_value in seeds[item['irrep']].items():
            for subset in itertools.combinations(range(16), k):
                mask = seed_mask
                value = seed_value
                for a in subset:
                    pair = (1<<a)|(1<<(31-a))
                    step, mask = wedge(pair, mask)
                    value *= phase(a)*step
                    if not value:
                        break
                if value:
                    expected_formal[mask] += value
        expected_formal = {mask: value for mask,value in expected_formal.items() if value}
        assert len(expected_formal) == item['terms']
        path = ROOT / item['payload']
        payload = path.read_bytes()
        assert payload[:8] == b'P06PSGH1' and sha(path) == item['payload_sha256']
        count = struct.unpack_from('<I', payload, 8)[0]
        assert len(payload) == 12 + 12*count
        observed = dict(struct.unpack_from('<Iq', payload, 12+12*i) for i in range(count))
        expected_theta = {reverse32(mask): value*cyclic_sign(reverse32(mask), item['formal_degree'])
                          for mask, value in expected_formal.items()}
        assert observed == expected_theta
        mutant_path = ROOT / item['mutant']
        mutant = mutant_path.read_bytes()
        assert sha(mutant_path) == item['mutant_sha256']
        assert mutant[24:] == payload[24:] and mutant[:16] == payload[:16]
        first = struct.unpack_from('<q', payload, 16)[0]
        assert struct.unpack_from('<q', mutant, 16)[0] == first+1
        entries.append({'name': name, 'direct_subset_terms': len(expected_formal),
                        'payload_terms': count, 'payload_sha256': sha(path),
                        'mutation_detected': mutant != payload})
        print(name, count, flush=True)
    receipt = {'schema': 'p06-grade12-geometric-cyclic-independent-audit-v1',
               'passed': True, 'entries': entries,
               'direct_method': 'Enumerate unordered Lefschetz-pair subsets and exterior insertion signs from the two gamma seed masks, then independently apply bit reversal and charge metric sign to every theta mask.',
               'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                                for path in (MANIFEST, GAMMA)},
               'scope': 'Independent exact nine geometric source/cyclic payload audit. Twenty nongeometric grade12 channels, GPU source membership, Fhat image and physical-null selector remain open.'}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
