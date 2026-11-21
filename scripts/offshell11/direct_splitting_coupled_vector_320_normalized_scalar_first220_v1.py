#!/usr/bin/env python3
"""Assemble the complete first 220 scalar source columns in one DVR coordinate frame."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
INDEX = BASE / 'coupled_vector_320_full_scalar_band_index_v1.json'
NORM = BASE / 'coupled_vector_320_scalar_row_normalization_k0_k5_v1.json'
ACTIVE = BASE / 'coupled_vector_320_full_scalar_active_diagonal_v1.json'
CORRECTION = BASE / 'coupled_vector_320_fk_degree2_old_kernel_correction_v1.json'
K5 = BASE / 'coupled_vector_320_factorized_scalar_k5_bands_v1.json'
FIRST64 = BASE / 'coupled_vector_320_normalized_scalar_first64_v1.json'
K6 = BASE / 'coupled_vector_320_factorized_scalar_k6_bands_v1.json'
FIRST95 = BASE / 'coupled_vector_320_normalized_scalar_first95_v1.json'
K7 = BASE / 'coupled_vector_320_factorized_scalar_k7_bands_v1.json'
FIRST132 = BASE / 'coupled_vector_320_normalized_scalar_first132_v1.json'
K8 = BASE / 'coupled_vector_320_factorized_scalar_k8_bands_v1.json'
FIRST173 = BASE / 'coupled_vector_320_normalized_scalar_first173_v1.json'
OUT = BASE / 'coupled_vector_320_normalized_scalar_first220_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def add(table, row, col, degree, real, imag=Fraction(0)):
    key = (row, col, degree)
    old_real, old_imag = table.get(key, (Fraction(0), Fraction(0)))
    table[key] = old_real + real, old_imag + imag


def modular_rank(table, prime, phase, s):
    width = 1 + max(col for _, col, _ in table)
    rows = [[0] * width for _ in range(496)]
    for (row, col, degree), (real, imag) in table.items():
        value = (real.numerator * pow(real.denominator, -1, prime) +
                 phase * imag.numerator * pow(imag.denominator, -1, prime)) % prime
        rows[row][col] = (rows[row][col] + value * pow(s, degree, prime)) % prime
    original = [row[:] for row in rows]
    identities = list(range(496))
    pivots = []
    rank = 0
    for col in range(width):
        pivot = next((i for i in range(rank, 496) if rows[i][col]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        identities[rank], identities[pivot] = identities[pivot], identities[rank]
        z = pow(rows[rank][col], -1, prime)
        for i in range(rank + 1, 496):
            if rows[i][col]:
                factor = rows[i][col] * z % prime
                for j in range(col, width):
                    rows[i][j] = (rows[i][j] - factor * rows[rank][j]) % prime
        pivots.append(col)
        rank += 1
        if rank == width:
            break
    selected = identities[:rank]
    determinant = None
    if rank == width:
        minor = [original[i][:] for i in selected]
        determinant = 1
        for col in range(width):
            pivot = next(i for i in range(col, width) if minor[i][col])
            if pivot != col:
                minor[col], minor[pivot] = minor[pivot], minor[col]
                determinant = -determinant
            value = minor[col][col]
            determinant = determinant * value % prime
            inverse = pow(value, -1, prime)
            for i in range(col + 1, width):
                if minor[i][col]:
                    factor = minor[i][col] * inverse % prime
                    for j in range(col, width):
                        minor[i][j] = (minor[i][j] - factor * minor[col][j]) % prime
        assert determinant % prime
    return {'prime': prime, 'imaginary_unit_mod_prime': phase,
            's_value': s, 'rank': rank, 'pivot_columns': pivots,
            'selected_original_rows': selected,
            'full_column_minor_determinant_mod_prime': determinant}


def main():
    index = json.loads(INDEX.read_text())
    normalization = json.loads(NORM.read_text())
    active = json.loads(ACTIVE.read_text())
    assert index['passed'] and normalization['passed'] and active['passed']
    scale = {x['source_column']: Fraction(
        x['primitive_to_unit_highest_numerator'],
        x['primitive_to_unit_highest_denominator'])
        for x in normalization['primitive_source_scales_k0_k4']}
    assert set(scale) == set(range(64)) and all(scale.values())
    table = {}
    for row, col, real, imag, denominator in active['entries']:
        if col < 220:
            add(table, row, col, 0,
                Fraction(real, denominator), Fraction(imag, denominator))
    inputs = [INDEX, NORM, ACTIVE, CORRECTION]
    band_count = 0
    for kind in ('wedge', 'contraction'):
        degrees = range(5) if kind == 'wedge' else range(1, 5)
        for source_degree in degrees:
            target_degree = source_degree + (1 if kind == 'wedge' else -1)
            path = BASE / (f'coupled_vector_320_full_scalar_{kind}_k{source_degree}_'
                           f'k{target_degree}_v1.json')
            inputs.append(path)
            data = json.loads(path.read_text())
            assert data['passed']
            columns = data.get('source_column_coordinates_by_radical_type',
                               data.get('source_column_coordinates'))
            source_start = index['by_radical_degree'][source_degree]['source_column_start']
            target_start = index['by_radical_degree'][target_degree]['target_row_start']
            assert len(columns) == data['shape'][1]
            for j, channels in enumerate(columns):
                if isinstance(channels, list):
                    values = [Fraction(x, channel['denominator'])
                              for channel in channels for x in channel['numerator']]
                else:
                    values = [Fraction(x, channels['denominator'])
                              for x in channels['numerator']]
                assert len(values) == data['shape'][0]
                col = source_start + j
                for r, value in enumerate(values):
                    if value:
                        add(table, target_start + r, col,
                            int(kind == 'contraction'), value / scale[col])
            band_count += 1
    assert band_count == 9
    k5 = json.loads(K5.read_text())
    assert k5['passed'] and k5['unit_highest_normalization']
    assert k5['wedge_shape'] == [46, 31]
    assert k5['contraction_shape'] == [32, 31]
    inputs.extend([K5, FIRST64])
    for kind in ('wedge', 'contraction'):
        target_degree = 6 if kind == 'wedge' else 4
        target_start = index['by_radical_degree'][target_degree]['target_row_start']
        columns = k5[f'{kind}_columns_by_target_type']
        for j, channels in enumerate(columns):
            values = [Fraction(x, channel['denominator'])
                      for channel in channels for x in channel['numerator']]
            assert len(values) == (46 if kind == 'wedge' else 32)
            for r, value in enumerate(values):
                if value:
                    add(table, target_start + r, 64+j,
                        int(kind == 'contraction'), value)
        band_count += 1
    assert band_count == 11
    k6 = json.loads(K6.read_text())
    assert k6['passed'] and k6['unit_highest_normalization']
    assert k6['wedge_shape'] == [54,37]
    assert k6['contraction_shape'] == [38,37]
    inputs.extend([K6,FIRST95])
    for kind in ('wedge','contraction'):
        target_degree = 7 if kind == 'wedge' else 5
        target_start = index['by_radical_degree'][target_degree]['target_row_start']
        columns = k6[f'{kind}_columns_by_target_type']
        for j, channels in enumerate(columns):
            values = [Fraction(x,channel['denominator'])
                      for channel in channels for x in channel['numerator']]
            assert len(values) == (54 if kind == 'wedge' else 38)
            for r,value in enumerate(values):
                if value:
                    add(table,target_start+r,95+j,int(kind == 'contraction'),value)
        band_count += 1
    assert band_count == 13
    k7 = json.loads(K7.read_text())
    assert k7['passed'] and k7['unit_highest_normalization']
    assert k7['wedge_shape'] == [56,41]
    assert k7['contraction_shape'] == [46,41]
    inputs.extend([K7,FIRST132])
    for kind in ('wedge','contraction'):
        target_degree = 8 if kind == 'wedge' else 6
        target_start = index['by_radical_degree'][target_degree]['target_row_start']
        columns = k7[f'{kind}_columns_by_target_type']
        for j, channels in enumerate(columns):
            values = [Fraction(x,channel['denominator'])
                      for channel in channels for x in channel['numerator']]
            assert len(values) == (56 if kind == 'wedge' else 46)
            for r,value in enumerate(values):
                if value:
                    add(table,target_start+r,132+j,int(kind == 'contraction'),value)
        band_count += 1
    assert band_count == 15
    k8 = json.loads(K8.read_text())
    assert k8['passed'] and k8['unit_highest_normalization']
    assert k8['wedge_shape'] == [54,47]
    assert k8['contraction_shape'] == [54,47]
    inputs.extend([K8,FIRST173])
    for kind in ('wedge','contraction'):
        target_degree = 9 if kind == 'wedge' else 7
        target_start = index['by_radical_degree'][target_degree]['target_row_start']
        columns = k8[f'{kind}_columns_by_target_type']
        for j, channels in enumerate(columns):
            values = [Fraction(x,channel['denominator'])
                      for channel in channels for x in channel['numerator']]
            assert len(values) == 54
            for r,value in enumerate(values):
                if value:
                    add(table,target_start+r,173+j,int(kind == 'contraction'),value)
        band_count += 1
    assert band_count == 17
    assert all(any(col == j for _, col, _ in table) for j in range(220))
    first173 = json.loads(FIRST173.read_text())
    assert first173['passed']
    for row,col,degree,rn,rd,inn,ind in first173['entries']:
        assert table.get((row,col,degree),(Fraction(0),Fraction(0))) == (
            Fraction(rn,rd),Fraction(inn,ind))
    first132 = json.loads(FIRST132.read_text())
    assert first132['passed']
    for row,col,degree,rn,rd,inn,ind in first132['entries']:
        assert table.get((row,col,degree),(Fraction(0),Fraction(0))) == (
            Fraction(rn,rd),Fraction(inn,ind))
    first95 = json.loads(FIRST95.read_text())
    assert first95['passed']
    for row,col,degree,rn,rd,inn,ind in first95['entries']:
        assert table.get((row,col,degree),(Fraction(0),Fraction(0))) == (
            Fraction(rn,rd),Fraction(inn,ind))
    first64 = json.loads(FIRST64.read_text())
    assert first64['passed']
    for row, col, degree, rn, rd, inn, ind in first64['entries']:
        assert table.get((row,col,degree), (Fraction(0),Fraction(0))) == (
            Fraction(rn,rd), Fraction(inn,ind))
    correction = json.loads(CORRECTION.read_text())
    assert correction['passed'] and not correction['old_degree2_kernel_claim_valid']
    leading = [Fraction(0)] * 220
    for multiplier, old in ((4, correction['checks'][1]),
                            (-21, correction['checks'][2])):
        scale = Fraction(*old['signed_highest_projection_scale'])
        for j, value in enumerate(old['archived_highest_source_coefficients']):
            leading[12 + j] += multiplier * scale * value
    diagonal_row25 = (Fraction(0), Fraction(0))
    for col, coefficient in enumerate(leading):
        real, imag = table.get((25, col, 0), (Fraction(0), Fraction(0)))
        diagonal_row25 = (diagonal_row25[0] + coefficient * real,
                          diagonal_row25[1] + coefficient * imag)
    expected = correction['four_a_minus_twentyone_b_active_output'][7]
    assert diagonal_row25 == (Fraction(expected[0], expected[1]),
                              Fraction(expected[2], expected[3]))
    assert diagonal_row25[1] == 38286336
    # The two chosen primes contain a square root of minus one via primitive root 3.
    modular = []
    for prime in (65537, 998244353):
        phase = pow(3, (prime - 1) // 4, prime)
        assert phase * phase % prime == prime - 1
        for s in (0, 1, 2):
            modular.append(modular_rank(table, prime, phase, s))
    entries = []
    for (row, col, degree), (real, imag) in sorted(table.items()):
        if real or imag:
            entries.append([row, col, degree,
                            real.numerator, real.denominator,
                            imag.numerator, imag.denominator])
    report = {
        'schema': 'coupled-vector-320-normalized-scalar-first220-v1',
        'passed': True,
        'shape': [496, 220],
        'complete_source_radical_degrees': [0, 1, 2, 3, 4, 5, 6, 7, 8],
        'complete_offdiagonal_bands': band_count,
        'nonzero_polynomial_entries': len(entries),
        'rejected_old_section_degree2_row25_replay': [
            diagonal_row25[0].numerator, diagonal_row25[0].denominator,
            diagonal_row25[1].numerator, diagonal_row25[1].denominator],
        'entries': entries,
        'modular_evaluation_checks': modular,
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (*inputs, Path(__file__))},
        'boundary': 'The first 220 source columns of the scalar coupled constraint are complete in one unit-highest source/target frame. Modular rank at a specialization supplies characteristic-zero lower bounds only; these columns do not settle the full 496x393 kernel, Fhat row, odd16 block, or irreducibility.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'nonzero_entries': len(entries),
                      'modular_ranks': [(x['prime'], x['s_value'], x['rank'])
                                        for x in modular]}))


if __name__ == '__main__':
    main()
