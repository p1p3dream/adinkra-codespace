#!/usr/bin/env python3
"""Full independent-coordinate Pauli-Fierz Hessian versus frozen KB."""
import hashlib
import itertools
import json
import random
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
layout = json.loads((ROOT / 'docs/11d-offshell-work/P00/legacy-layouts.json').read_text())['formats']['EQSUSYP1']
path = ROOT / layout['path']
assert path.stat().st_size == layout['expected_bytes']
digest = hashlib.sha256()
with path.open('rb') as stream:
    for block in iter(lambda: stream.read(8 * 1024 * 1024), b''):
        digest.update(block)
assert digest.hexdigest() == layout['sha256']

sym = list(itertools.combinations_with_replacement(range(11), 2))
index = {pair: slot for slot, pair in enumerate(sym)}
assert len(sym) == 66


def sigma(axis):
    return 1 if axis == 0 else -1


def pair(a, b):
    return index[(a, b) if a <= b else (b, a)]


def hessian_twice(raise_second_divergence_derivative):
    # Coefficients are twice the Hessian, so all four printed action terms
    # can be accumulated as integers without introducing rational arrays.
    result = np.zeros((66, 66, 66), dtype=np.int32)

    def add(momentum, first, second, twice_lagrangian_coefficient):
        result[momentum, first, second] += twice_lagrangian_coefficient
        result[momentum, second, first] += twice_lagrangian_coefficient

    # -1/2 (partial_mu h_nu_rho)(partial^mu h^nu_rho)
    for mu in range(11):
        for slot, (a, b) in enumerate(sym):
            multiplicity = 1 if a == b else 2
            add(pair(mu, mu), slot, slot, -sigma(mu) * sigma(a) * sigma(b) * multiplicity)
    # +(partial_mu h^mu_rho)(partial^nu h_nu_rho)
    for mu in range(11):
        for nu in range(11):
            momentum = pair(mu, nu)
            for rho in range(11):
                raised_derivative = sigma(nu) if raise_second_divergence_derivative else 1
                add(momentum, pair(mu, rho), pair(nu, rho),
                    2 * sigma(mu) * sigma(rho) * raised_derivative)
            # -(partial_mu h)(partial_nu h^nu_mu)
            for lam in range(11):
                add(momentum, pair(lam, lam), pair(mu, nu),
                    -2 * sigma(lam) * sigma(mu) * sigma(nu))
    # +1/2 (partial_mu h)(partial^mu h)
    for mu in range(11):
        for lam in range(11):
            for kap in range(11):
                add(pair(mu, mu), pair(lam, lam), pair(kap, kap),
                    sigma(mu) * sigma(lam) * sigma(kap))
    return result


correct = hessian_twice(True)
wrong_derivative = hessian_twice(False)
kb = np.memmap(path, dtype='<i2', mode='r', offset=layout['arrays'][0]['offset'], shape=(66, 232, 232))
stored_metric = kb[:, :66, :66]
assert np.array_equal(correct, 2 * stored_metric)
assert np.array_equal(correct, correct.transpose(0, 2, 1))
mutation_residuals = int(np.count_nonzero(wrong_derivative - correct))
assert mutation_residuals == 1320
direct_action_evaluations = 0
for seed in range(16):
    rng = random.Random(110400 + seed)
    p = [rng.randrange(-2, 3) for _ in range(11)]
    h = [rng.randrange(-2, 3) for _ in range(66)]
    matrix = [[h[pair(a, b)] for b in range(11)] for a in range(11)]
    trace = sum(sigma(a) * matrix[a][a] for a in range(11))
    first = sum(sigma(mu) * p[mu] ** 2 * sigma(a) * sigma(b) * matrix[a][b] ** 2
                for mu in range(11) for a in range(11) for b in range(11))
    second = sum((sum(p[mu] * sigma(mu) * sigma(rho) * matrix[mu][rho] for mu in range(11)))
                 * (sum(p[nu] * sigma(nu) * matrix[nu][rho] for nu in range(11)))
                 for rho in range(11))
    third = trace * sum(p[mu] * p[nu] * sigma(mu) * sigma(nu) * matrix[mu][nu]
                        for mu in range(11) for nu in range(11))
    fourth = trace * trace * sum(sigma(mu) * p[mu] ** 2 for mu in range(11))
    four_lagrangian = -2 * first + 4 * second - 4 * third + 2 * fourth
    contracted = sum(int(correct[slot, i, j]) * p[u] * p[v] * h[i] * h[j]
                     for slot, (u, v) in enumerate(sym) for i in range(66) for j in range(66)
                     if correct[slot, i, j])
    assert four_lagrangian == contracted, seed
    direct_action_evaluations += 1
print(json.dumps({
    'schema': 'offshell11-source-metric-hessian-v1',
    'source': 'arXiv:0901.3651 Part I Eq.(fract), free Pauli-Fierz action',
    'source_signature': '(+,-,...,-)',
    'stored_signature': '(-,+,...,+)',
    'formal_derivative_phase': 'none',
    'identity': 'source independent-coordinate metric Hessian = stored KB metric block',
    'coefficients_checked': int(correct.size),
    'nonzero_coefficients': int(np.count_nonzero(correct)),
    'max_abs_twice_hessian_coefficient': int(np.max(np.abs(correct))),
    'wrong_raised_derivative_mutation_residuals': mutation_residuals,
    'direct_action_evaluations': direct_action_evaluations,
    'EQSUSYP1_sha256': layout['sha256'],
    'scope': 'free Pauli-Fierz action sector only; gravitino, Fourier and field rescalings remain open',
}, indent=2, sort_keys=True))
