#!/usr/bin/env python3
"""Assemble and certify the complete 496 by 393 scalar coupled constraint."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
INDEX = BASE / 'coupled_vector_320_full_scalar_band_index_v1.json'
ACTIVE = BASE / 'coupled_vector_320_full_scalar_active_diagonal_v1.json'
FIRST = BASE / 'coupled_vector_320_normalized_scalar_first220_v1.json'
OUT = BASE / 'coupled_vector_320_normalized_scalar_full_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def add(table, row, col, degree, real, imag=Fraction(0)):
    key = row, col, degree
    a, b = table.get(key, (Fraction(0), Fraction(0)))
    table[key] = a + real, b + imag


def modular_rank(table, prime, phase, s):
    matrix = np.zeros((496, 393), dtype=np.int64)
    for (row, col, degree), (real, imag) in table.items():
        value = (real.numerator * pow(real.denominator, -1, prime) +
                 phase * imag.numerator * pow(imag.denominator, -1, prime)) % prime
        matrix[row, col] = (int(matrix[row, col]) + value * pow(s, degree, prime)) % prime
    work = matrix.copy()
    row_ids = list(range(496))
    rank = 0
    pivots = []
    determinant = 1
    for col in range(393):
        candidates = np.flatnonzero(work[rank:, col])
        if not len(candidates):
            continue
        pivot = rank + int(candidates[0])
        work[[rank, pivot]] = work[[pivot, rank]]
        row_ids[rank], row_ids[pivot] = row_ids[pivot], row_ids[rank]
        value = int(work[rank, col])
        determinant = determinant * value % prime
        inv = pow(value, -1, prime)
        if rank + 1 < 496:
            factors = work[rank+1:, col] * inv % prime
            work[rank+1:, col:] = (
                work[rank+1:, col:] - factors[:, None] * work[rank, col:]
            ) % prime
        pivots.append(col)
        rank += 1
        if rank == 393:
            break
    selected = row_ids[:rank]
    if rank == 393:
        # Independent determinant replay on the selected square minor.
        minor = matrix[selected].copy()
        replay = 1
        for col in range(393):
            candidates = np.flatnonzero(minor[col:, col])
            assert len(candidates)
            pivot = col + int(candidates[0])
            if pivot != col:
                minor[[col, pivot]] = minor[[pivot, col]]
                replay = -replay
            value = int(minor[col, col])
            replay = replay * value % prime
            if col + 1 < 393:
                factors = minor[col+1:, col] * pow(value, -1, prime) % prime
                minor[col+1:, col:] = (
                    minor[col+1:, col:] - factors[:, None] * minor[col, col:]
                ) % prime
        assert replay == determinant
    else:
        determinant = None
    return {'prime': prime, 'imaginary_unit_mod_prime': phase,
            's_value': s, 'rank': rank, 'pivot_columns': pivots,
            'selected_original_rows': selected,
            'full_column_minor_determinant_mod_prime': determinant}


def main():
    index = json.loads(INDEX.read_text())
    active = json.loads(ACTIVE.read_text())
    first = json.loads(FIRST.read_text())
    assert index['passed'] and active['passed'] and first['passed']
    assert first['shape'] == [496, 220]
    table = {}
    for row, col, degree, rn, rd, inn, ind in first['entries']:
        add(table, row, col, degree, Fraction(rn, rd), Fraction(inn, ind))
    for row, col, rn, inn, denominator in active['entries']:
        if col >= 220:
            add(table, row, col, 0, Fraction(rn, denominator),
                Fraction(inn, denominator))
    inputs = [INDEX, ACTIVE, FIRST]
    bands = 0
    for degree in range(9, 17):
        path = BASE / f'coupled_vector_320_factorized_scalar_k{degree}_bands_v1.json'
        data = json.loads(path.read_text())
        assert data['passed'] and data['unit_highest_normalization']
        assert data['source_degree'] == degree
        inputs.append(path)
        source_start = index['by_radical_degree'][degree]['source_column_start']
        source_count = index['by_radical_degree'][degree]['source_columns']
        for mode in ('wedge', 'contraction'):
            target_degree = degree + (1 if mode == 'wedge' else -1)
            columns = data[f'{mode}_columns_by_target_type']
            assert len(columns) == source_count
            target_rows = (index['by_radical_degree'][target_degree]['target_rows']
                           if target_degree <= 16 else 0)
            assert data[f'{mode}_shape'] == [target_rows, source_count]
            if target_degree <= 16:
                target_start = index['by_radical_degree'][target_degree]['target_row_start']
            for j, channels in enumerate(columns):
                values = [Fraction(value, channel['denominator'])
                          for channel in channels for value in channel['numerator']]
                assert len(values) == target_rows
                for r, value in enumerate(values):
                    if value:
                        add(table, target_start + r, source_start + j,
                            int(mode == 'contraction'), value)
            if target_degree <= 16:
                bands += 1
    assert bands == 15
    assert all(any(col == j and (real or imag)
                   for (_, col, _), (real, imag) in table.items())
               for j in range(393))
    for row, col, degree, rn, rd, inn, ind in first['entries']:
        assert table[row, col, degree] == (Fraction(rn, rd), Fraction(inn, ind))
    modular = []
    for prime in (65537, 998244353):
        phase = pow(3, (prime-1)//4, prime)
        assert phase*phase % prime == prime-1
        for s in (0, 1, 2):
            check = modular_rank(table, prime, phase, s)
            modular.append(check)
            print(f'prime {prime} s={s} rank={check["rank"]}', flush=True)
    entries = [[row, col, degree, real.numerator, real.denominator,
                imag.numerator, imag.denominator]
               for (row, col, degree), (real, imag) in sorted(table.items())
               if real or imag]
    report = {
        'schema': 'coupled-vector-320-normalized-scalar-full-v1',
        'passed': True,
        'shape': [496, 393],
        'complete_source_radical_degrees': list(range(17)),
        'complete_offdiagonal_bands': 32,
        'nonzero_polynomial_entries': len(entries),
        'entries': entries,
        'modular_evaluation_checks': modular,
        'input_sha256': {str(p.relative_to(ROOT)): sha(p)
                         for p in (*inputs, Path(__file__))},
        'boundary': 'Complete scalar coupled constraint in the unit-highest Spin9 invariant sector. Modular evaluations supply characteristic-zero rank lower bounds. This alone does not give the intrinsic Fhat readout, odd16 closure, physical quotient, or unrestricted irreducibility.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'nonzero_entries': len(entries),
                      'modular_ranks': [(x['prime'], x['s_value'], x['rank'])
                                        for x in modular]}))


if __name__ == '__main__':
    main()
