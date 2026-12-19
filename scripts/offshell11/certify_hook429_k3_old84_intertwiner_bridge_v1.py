#!/usr/bin/env python3
"""Exact bridge from eight parity-eligible old k3 lines to 84-null intertwiners."""

import gzip
import hashlib
import json
from fractions import Fraction
from pathlib import Path

import direct_splitting_fourform330_d1_84p_n3_action as intertwiners
from certify_hook429_low_degree_mixed_null_relation_v1 import G, ZERO, kernel
from certify_hook429_k3_k4_first_symbol_lift_v1 import right_solve

ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
SOURCE = OLD / 'coupled_vector_320_full_scalar_source_k3_v1.json'
INTERTWINERS = OLD / '84p_n3_intertwiners.json.gz'
NORMAL = OLD / 'coupled_vector_320_scalar_row_normalization_k0_k5_v1.json'
HEADS = BASE / 'hook429_k3_parity_eligible_active_intersection_v1.json'
OUT = BASE / 'hook429_k3_old84_intertwiner_bridge_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    source_report, normal, heads = [json.loads(path.read_text())
                                    for path in (SOURCE, NORMAL, HEADS)]
    assert all(row['passed'] for row in (source_report, normal, heads))
    source_path = ROOT / source_report['payload_path']
    assert sha(source_path) == source_report['payload_sha256']
    source = json.loads(gzip.decompress(source_path.read_bytes()))['blocks']
    archived = json.loads(gzip.decompress(INTERTWINERS.read_bytes()))['intertwiners']
    assert len(source) == 19 and len(archived) == 84
    basis = []
    for channel in range(4):
        column = {}
        for external in intertwiners.TRIPLES:
            dual, factor = intertwiners.abstract_metric_dual(external)
            index = intertwiners.TRIPLE_INDEX[dual]
            for vector, spin, radical, numerator, denominator in archived[index][channel]:
                key = external, vector, spin, tuple(radical)
                assert key not in column
                column[key] = Fraction(factor * numerator, denominator)
        basis.append(column)
    selected = [21, 22, 25, 26, 32, 33, 35, 36]
    raw = {}
    for global_col in selected:
        null_leg = 9 if global_col in (21, 25, 32, 35) else 10
        column = {}
        for kind, axes, vector, spin, radical, coefficient in source[
                global_col - 20]['primitive_coefficients']:
            assert kind == 'form' and axes[-1] == null_leg
            key = tuple(axes[:3]), vector, spin, tuple(radical)
            assert key not in column
            column[key] = Fraction(coefficient)
        raw[global_col] = column
    keys = sorted(set().union(*(set(column) for column in
                                (*basis, *raw.values()))))
    selected_rows = []
    selected_keys = []
    current_rank = 0
    for key in keys:
        row = [G(column.get(key, 0)) for column in basis]
        if not any(row):
            continue
        rank = kernel(selected_rows + [row])[0]
        if rank > current_rank:
            selected_rows.append(row)
            selected_keys.append(key)
            current_rank = rank
        if current_rank == 4:
            break
    assert current_rank == 4
    scales = {row['source_column']: Fraction(
        row['primitive_to_unit_highest_numerator'],
        row['primitive_to_unit_highest_denominator'])
        for row in normal['primitive_source_scales_k0_k4']}
    maps = {}
    for global_col in selected:
        column = raw[global_col]
        coefficients, _ = right_solve(
            selected_rows, [G(column.get(key, 0)) for key in selected_keys])
        assert all(not value.i for value in coefficients)
        assert all(sum((G(basis[channel].get(key, 0)) * coefficients[channel]
                        for channel in range(4)), ZERO) == G(column.get(key, 0))
                   for key in keys)
        maps[global_col] = [value.r / scales[global_col]
                            for value in coefficients]
    assert all(maps[a] == maps[b] for a, b in
               ((21, 22), (25, 26), (32, 33), (35, 36)))
    head_maps = []
    for index, head in enumerate(heads[
            'old_projection_rank_five_primitive_active_null_sections']):
        mapped = {'p': [ZERO] * 4, 'n': [ZERO] * 4}
        for col, real, imaginary in head['old_coefficients']:
            branch = 'p' if col in (21, 25, 32, 35) else 'n'
            mapped[branch] = [a + G(Fraction(real), Fraction(imaginary)) * G(b)
                              for a, b in zip(mapped[branch], maps[col])]
        head_maps.append({
            'head_index': index,
            'p_intertwiner_coefficients': [
                [z.r.numerator, z.r.denominator,
                 z.i.numerator, z.i.denominator] for z in mapped['p']],
            'n_intertwiner_coefficients': [
                [z.r.numerator, z.r.denominator,
                 z.i.numerator, z.i.denominator] for z in mapped['n']],
        })
    assert head_maps[1]['p_intertwiner_coefficients'] == [
        [2, 1, 0, 1], [0, 1, 0, 1], [-2, 1, 0, 1], [0, 1, 0, 1]]
    assert head_maps[1]['n_intertwiner_coefficients'] == [
        [3, 1, 0, 1], [0, 1, 0, 1], [-3, 1, 0, 1], [0, 1, 0, 1]]
    report = {
        'schema': 'hook429_k3_old84_intertwiner_bridge_v1',
        'passed': True,
        'external_triples_checked': 84,
        'abstract_coefficient_keys_checked': len(keys),
        'archived_intertwiner_rank': current_rank,
        'old_columns': selected,
        'unit_highest_old_to_intertwiner': [
            {'old_column': col,
             'coefficients': [[z.numerator, z.denominator] for z in maps[col]]}
            for col in selected],
        'head_maps': head_maps,
        'all_abstract_coefficients_match_exactly': True,
        'proof': 'Each of the eight parity-eligible one-null old degree-three scalar lines is compared with the archived four 84-null/N3 intertwiners after the exact dual external-three-form metric factor. Four independent coefficient keys determine its change-of-basis row, and all abstract source coefficients across all 84 external triples are replayed exactly. Unit-highest normalization then gives the displayed p- and n-null source-channel coordinates for all five active-null heads.',
        'boundary': 'This is a source-tensor basis bridge only. The p and n null-leg L330 actions are different and may cancel in the physical readout. No Fhat scalar overlap, C_sigma source membership, complete regular identity, gauge descent or irreducibility follows.',
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in
                         (SOURCE, source_path, INTERTWINERS, NORMAL, HEADS,
                          Path(intertwiners.__file__), Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'keys': len(keys),
                      'displayed_head': head_maps[1]}))


if __name__ == '__main__':
    main()
