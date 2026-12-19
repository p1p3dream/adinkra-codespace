#!/usr/bin/env python3
"""Exact full-rank degree-three old-plus-hook active/wedge symbol."""

import collections
import gzip
import hashlib
import json
from fractions import Fraction
from pathlib import Path

from certify_hook429_low_degree_mixed_null_relation_v1 import G, ZERO, kernel
from certify_hook429_k3_parity_eligible_active_intersection_v1 import rank_mod


ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
OLD_ACTIVE = OLD / 'coupled_vector_320_full_scalar_active_diagonal_v1.json'
HOOK_ACTIVE = BASE / 'hook429_k3_active_factor_v1.json'
OLD_WEDGE = OLD / 'coupled_vector_320_full_scalar_wedge_k3_k4_v1.json'
HOOK_WEDGE = BASE / 'hook429_k3_full_k4_wedge_v1.json'
OLD_NORMAL = OLD / 'coupled_vector_320_scalar_row_normalization_k0_k5_v1.json'
HOOK_SOURCE = BASE / 'hook429_k3_full_scalar_basis_v1.json'
HOOK_HIGHEST = BASE / 'hook429_k3_odd_highest_v1.json'
RADICAL = OLD / 'coupled_vector_320_radical_highest_k3_v1.json'
INDEX = OLD / 'coupled_vector_320_full_scalar_band_index_v1.json'
OUT = BASE / 'hook429_k3_full_active_wedge_injectivity_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def hook_scales(source, highest, radical):
    scales = {}
    for line in source:
        local = line['hook_k3_local_column']
        block = 0 if local < 14 else 1
        line_index = local if block == 0 else local - 14
        functional = {tuple(sorted(15 - a for a in axes)): -value
                      for axes, value in radical['irreps'][block]['basis_support']}
        actual = collections.defaultdict(int)
        for hook, vector, spinor, rad, value in line['primitive_coefficients']:
            actual[(tuple(hook), vector, spinor)] += (
                value * functional.get(tuple(rad), 0))
        actual = {key: value for key, value in actual.items() if value}
        expected = {(tuple(key[:3]), key[3], key[4]): value
                    for key, value in highest['blocks'][block]['basis'][line_index]}
        assert set(actual) == set(expected)
        ratios = {Fraction(actual[key], expected[key]) for key in expected}
        assert len(ratios) == 1
        scales[local] = ratios.pop()
    assert len(scales) == 24
    assert [scales[j] for j in range(24)] == [
        Fraction(7), Fraction(7), *([Fraction(21)] * 12),
        *([Fraction(-14)] * 10)]
    return scales


def main():
    paths = (OLD_ACTIVE, HOOK_ACTIVE, OLD_WEDGE, HOOK_WEDGE,
             OLD_NORMAL, HOOK_SOURCE, HOOK_HIGHEST, RADICAL, INDEX)
    data = [json.loads(path.read_text()) for path in paths]
    assert all(row['passed'] for row in data)
    old_active, hook_active, old_wedge, hook_wedge, old_normal, \
        hook_source, hook_highest, radical, index = data
    payload_path = ROOT / hook_source['payload_path']
    assert sha(payload_path) == hook_source['payload_sha256']
    source = json.loads(gzip.decompress(payload_path.read_bytes()))['lines']
    scales = hook_scales(source, hook_highest, radical)
    old_scales = {
        row['source_column']: Fraction(
            row['primitive_to_unit_highest_numerator'],
            row['primitive_to_unit_highest_denominator'])
        for row in old_normal['primitive_source_scales_k0_k4']}
    assert len(index['source_line_ids'][20:39]) == 19
    assert len(index['target_line_ids'][26:50]) == 24
    assert len(index['target_line_ids'][50:82]) == 32
    active = [[ZERO for _ in range(43)] for _ in range(24)]
    for row, col, real, imaginary, denominator in old_active['entries']:
        if 26 <= row < 50 and 20 <= col < 39:
            active[row - 26][col - 20] = G(
                Fraction(real, denominator), Fraction(imaginary, denominator))
    offset = 0
    for block in hook_active['blocks']:
        for row, line in enumerate(block['coefficient_numerators']):
            for col, (real, imaginary) in enumerate(line):
                active[offset + row][19 + offset + col] = G(
                    Fraction(real, block['coefficient_denominator']),
                    Fraction(imaginary, block['coefficient_denominator']))
        offset += block['source_columns']
    assert offset == 24
    wedge = [[ZERO for _ in range(43)] for _ in range(32)]

    def insert_wedge(channels, column, scale):
        row = 0
        for channel in channels:
            for numerator in channel['numerator']:
                wedge[row][column] = G(
                    Fraction(numerator, channel['denominator']) / scale)
                row += 1
        assert row == 32

    assert len(old_wedge['source_column_coordinates_by_radical_type']) == 19
    for j, channels in enumerate(old_wedge[
            'source_column_coordinates_by_radical_type']):
        insert_wedge(channels, j, old_scales[20 + j])
    assert [line['hook_k3_local_column'] for line in hook_wedge['columns']] == (
        list(range(24)))
    for line in hook_wedge['columns']:
        local = line['hook_k3_local_column']
        insert_wedge(line['channels'], 19 + local, scales[local])
    stacked = active + wedge
    exact = {name: kernel(matrix)[0]
             for name, matrix in (('active', active), ('wedge', wedge),
                                  ('stacked', stacked))}
    assert exact == {'active': 23, 'wedge': 30, 'stacked': 43}
    independent = {}
    for prime, imaginary_unit in ((65521, 24297), (65537, 256)):
        assert imaginary_unit * imaginary_unit % prime == prime - 1
        ranks = {name: rank_mod(matrix, prime, imaginary_unit)
                 for name, matrix in (('active', active), ('wedge', wedge),
                                      ('stacked', stacked))}
        assert ranks == exact
        independent[str(prime)] = ranks
    report = {
        'schema': 'hook429_k3_full_active_wedge_injectivity_v1',
        'passed': True,
        'source_columns': {'old': 19, 'hook': 24, 'total': 43},
        'target_rows': {'active_degree3': 24, 'wedge_degree4': 32,
                        'stacked': 56},
        'hook_primitive_to_unit_highest': [
            [scales[j].numerator, scales[j].denominator] for j in range(24)],
        'exact_ranks': exact,
        'independent_modular_ranks': independent,
        'degree_three_only_projected_constraint_kernel_dimension': 0,
        'proof': 'All 24 primitive hook scalar lines are projected by the signed complementary radical-highest functional to pin their unit-highest scales. The archived old 24-by-19 active block and 32-by-19 wedge block are joined to the independently certified hook 24-by-24 active block and 32-by-24 full-tensor wedge block in the common scalar target order. Exact Gaussian-rational elimination gives stacked rank 43 on 43 source columns. Two separate Gaussian prime-field reductions reproduce all three ranks.',
        'boundary': 'No nonzero source supported solely in radical degree three solves the projected first-D equation in this fixed old-plus-hook scalar category. Degree-four and higher source corrections, lower-degree mixtures, s-adic lifts, C_sigma, Fhat scalar image and irreducibility remain open. This is not an obstruction to a degree-three leading term accompanied by degree-four corrections.',
        'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                         for path in (*paths, payload_path,
                                      Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'ranks': exact}))


if __name__ == '__main__':
    main()
