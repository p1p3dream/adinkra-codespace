#!/usr/bin/env python3
"""Independent finite-field replay of all five polynomial hook identities."""

import hashlib
import json
from pathlib import Path

from certify_hook429_degree02_modular_replay_v1 import FILES, matrix_at, rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
LIFTS = BASE / 'hook429_degree02_polynomial_lifts_v1.json'
OUT = BASE / 'hook429_degree02_polynomial_modular_audit_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    data = {key: json.loads(path.read_text()) for key, path in FILES.items()}
    lifts = json.loads(LIFTS.read_text())
    assert all(value['passed'] for value in data.values()) and lifts['passed']
    assert len(lifts['solutions']) == 5
    checks = []
    for prime in (65537, 998244353):
        imaginary = pow(3, (prime - 1) // 4, prime)
        assert imaginary * imaginary % prime == prime - 1
        for s in (0, 1, 2, prime - 1):
            matrix = matrix_at(data, s, prime, imaginary)
            measured_rank = rank(matrix, prime)
            assert measured_rank == 42
            residual_supports = []
            for solution in lifts['solutions']:
                v0 = solution['constant_source_gaussian_integers']
                v1 = solution['s_source_gaussian_integers']
                column = [(r0 + s * r1 + imaginary * (i0 + s * i1)) % prime
                          for (r0, i0), (r1, i1) in zip(v0, v1)]
                residual = [sum(value * column[j] for j, value in enumerate(row)) % prime
                            for row in matrix]
                residual_supports.append(sum(bool(z) for z in residual))
                assert not any(residual)
            checks.append({'prime': prime, 's': -1 if s == prime - 1 else s,
                           'rank': measured_rank,
                           'polynomial_identity_residual_supports': residual_supports})
    report = {
        'schema': 'hook429_degree02_polynomial_modular_audit_v1', 'passed': True,
        'checks': checks,
        'boundary': 'Independent finite-field evaluation of all five saved polynomial identities at four momentum parameters and two primes. Exact coefficient proof remains in the polynomial-lift certificate; no Fhat, source or off-shell conclusion follows.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (*FILES.values(), LIFTS,
                          Path(matrix_at.__code__.co_filename).resolve(),
                          Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'checks': len(checks)}))


if __name__ == '__main__':
    main()
