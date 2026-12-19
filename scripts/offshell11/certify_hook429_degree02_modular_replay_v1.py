#!/usr/bin/env python3
"""Independent modular evaluation of the two degree-two regular identities."""

import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
FILES = {
    'old': OLD / 'coupled_vector_320_normalized_scalar_full_v1.json',
    'k0': BASE / 'hook429_k0_physical_operator_v1.json',
    'w0': BASE / 'hook429_k0_k1_wedge_v1.json',
    'k1': BASE / 'hook429_k1_active_factor_v1.json',
    'w1': BASE / 'hook429_k1_k2_wedge_v1.json',
    'c1': BASE / 'hook429_k1_k0_contraction_v1.json',
    'k2': BASE / 'hook429_k2_active_factor_v1.json',
    'n2': BASE / 'hook429_k2_scalar_normalization_v1.json',
    'w2': BASE / 'hook429_k2_k3_wedge_v1.json',
    'join': BASE / 'hook429_degree02_mixed_regular_screen_v1.json',
}
OUT = BASE / 'hook429_degree02_modular_replay_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(matrix, prime):
    a = [row[:] for row in matrix]
    row = 0
    for col in range(47):
        pivot = next((i for i in range(row, 50) if a[i][col]), None)
        if pivot is None:
            continue
        a[row], a[pivot] = a[pivot], a[row]
        inverse = pow(a[row][col], -1, prime)
        for j in range(col, 47):
            a[row][j] = a[row][j] * inverse % prime
        for i in range(row + 1, 50):
            if a[i][col]:
                factor = a[i][col]
                for j in range(col, 47):
                    a[i][j] = (a[i][j] - factor * a[row][j]) % prime
        row += 1
        if row == 47:
            break
    return row


def matrix_at(data, s, prime, imaginary):
    a = [[0] * 47 for _ in range(50)]

    def put(row, col, real, imag, denominator=1):
        value = ((real + imaginary * imag) * pow(denominator, -1, prime)) % prime
        a[row][col] = (a[row][col] + value) % prime

    for row, col, power, rn, rd, inn, ind in data['old']['entries']:
        if col < 20:
            put(row, col, rn * pow(rd, -1, prime) * pow(s, power, prime),
                inn * pow(ind, -1, prime) * pow(s, power, prime))

    def block(row_offset, col_offset, numerators, denominator):
        for i, line in enumerate(numerators):
            for j, (real, imag) in enumerate(line):
                if real or imag:
                    put(row_offset + i, col_offset + j, real, imag, denominator)

    block(0, 20, data['k0']['attempts'][0]['coefficient_matrix'], 1)
    block(2, 20, data['w0']['coefficient_numerators'],
          data['w0']['coefficient_denominator'])
    block(2, 22, data['k1']['coefficient_numerators'],
          data['k1']['coefficient_denominator'])
    for offset, item in zip((10, 18), data['w1']['blocks']):
        block(offset, 22, item['coefficient_numerators'],
              item['coefficient_denominator'])
    for row_offset, col_offset, item in zip((10, 18), (31, 40), data['k2']['blocks']):
        block(row_offset, col_offset, item['coefficient_numerators'],
              item['coefficient_denominator'])
    for offset, item in zip((26, 40), data['w2']['blocks']):
        block(offset, 31, item['coefficient_numerators'],
              item['coefficient_denominator'])
    if s:
        for i, line in enumerate(data['c1']['coefficient_numerators']):
            for j, (real, imag) in enumerate(line):
                if real or imag:
                    put(i, 22 + j, s * real, s * imag,
                        data['c1']['coefficient_denominator'])
        for i, line in enumerate(data['n2']['normalized_k2_to_k1_contraction_numerators']):
            for j, real in enumerate(line):
                if real:
                    put(2 + i, 31 + j, s * real, 0,
                        data['n2']['normalized_k2_to_k1_contraction_denominator'])
    return a


def main():
    data = {key: json.loads(path.read_text()) for key, path in FILES.items()}
    assert all(value['passed'] for value in data.values())
    vectors = data['join']['constant_source_primitive_kernel_basis']
    assert len(vectors) == 2
    checks = []
    for prime in (65537, 998244353):
        imaginary = pow(3, (prime - 1) // 4, prime)
        assert imaginary * imaginary % prime == prime - 1
        for s in (0, 1, 2, prime - 1):
            matrix = matrix_at(data, s, prime, imaginary)
            measured_rank = rank(matrix, prime)
            assert measured_rank == 42
            residues = []
            for vector in vectors:
                column = [(r + imaginary * i) % prime for r, i in vector]
                residual = [sum(value * column[j] for j, value in enumerate(row)) % prime
                            for row in matrix]
                residues.append(sum(bool(x) for x in residual))
                assert not any(residual)
            mutation = [(r + imaginary * i) % prime for r, i in vectors[1]]
            mutation[18] = (mutation[18] + 1) % prime
            mutated = [sum(value * mutation[j] for j, value in enumerate(row)) % prime
                       for row in matrix]
            assert any(mutated)
            checks.append({'prime': prime, 's': int(s if s != prime - 1 else -1),
                           'rank': measured_rank,
                           'kernel_residual_supports': residues,
                           'mutated_second_vector_residual_support':
                               sum(bool(x) for x in mutated)})
    report = {
        'schema': 'hook429_degree02_modular_replay_v1', 'passed': True,
        'evaluation_checks': checks,
        'boundary': 'Independent finite-field evaluation of the complete low-degree operator and two saved constant-source identities. This corroborates polynomial exactness but does not provide intrinsic Fhat readout, source condition, or off-shell closure.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (*FILES.values(), Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'ranks': [(x['prime'], x['s'], x['rank']) for x in checks]}))


if __name__ == '__main__':
    main()
