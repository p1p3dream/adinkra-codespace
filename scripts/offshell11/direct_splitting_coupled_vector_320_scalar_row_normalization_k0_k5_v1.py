#!/usr/bin/env python3
"""Bind primitive low-degree source lines to common highest-contraction coordinates."""

import collections
import gzip
import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
INDEX = BASE / 'coupled_vector_320_full_scalar_band_index_v1.json'
K0 = BASE / 'coupled_vector_320_morita_source_scalar_n0_v1.json'
K1 = BASE / 'coupled_vector_320_source_scalar_n1_v1.json'
K1_FACTOR = BASE / 'coupled_vector_320_source_spinor_factor_highest_v1.json'
K2 = BASE / 'coupled_vector_320_full_scalar_source_k2_v1.json'
K2_FACTOR = BASE / 'coupled_vector_320_even_factor_36_84_highest_v1.json'
K3 = BASE / 'coupled_vector_320_full_scalar_source_k3_v1.json'
K3_FACTOR = BASE / 'coupled_vector_320_odd_factor_degree3_highest_v1.json'
K4 = BASE / 'coupled_vector_320_full_scalar_source_k4_v1.json'
K4_FACTOR = BASE / 'coupled_vector_320_even_factor_degree4_highest_v1.json'
K5_MODULE = BASE / 'coupled_vector_320_radical_module_k5_v1.json'
OUT = BASE / 'coupled_vector_320_scalar_row_normalization_k0_k5_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def key(record):
    kind, axes, physical_kind, physical_axes = record[:4]
    return (kind, tuple(axes), physical_kind,
            tuple(physical_axes) if isinstance(physical_axes, list) else physical_axes)


def projection(records, functional):
    result = collections.defaultdict(int)
    for record in records:
        radical = record[-2]
        if isinstance(radical, int):
            radical = (radical,)
        else:
            radical = tuple(radical)
        result[key(record)] += record[-1] * functional.get(radical, 0)
    return {k: v for k, v in result.items() if v}


def highest_factor(line):
    result = collections.defaultdict(int)
    for record in line:
        result[key(record)] += record[-1]
    return {k: v for k, v in result.items() if v}


def ratio(actual, expected):
    assert actual and set(actual) == set(expected)
    values = {Fraction(actual[k], v) for k, v in expected.items()}
    assert len(values) == 1
    value = next(iter(values))
    assert value and all(actual[k] == value * v for k, v in expected.items())
    return value


def main():
    index = json.loads(INDEX.read_text())
    assert index['passed']
    inputs = [INDEX, K0, K1, K1_FACTOR, K2, K2_FACTOR,
              K3, K3_FACTOR, K4, K4_FACTOR, K5_MODULE]
    scales = []
    degree0 = json.loads(K0.read_text())['basis']
    for j, line in enumerate(degree0):
        assert len(line) == len(highest_factor(line))
        scales.append({'source_column': j, 'radical_degree': 0,
                       'radical_irrep_index': 0, 'factor_copy': j,
                       'primitive_to_unit_highest_numerator': 1,
                       'primitive_to_unit_highest_denominator': 1,
                       'highest_projection_cells_checked': len(line)})

    degree1 = json.loads(K1.read_text())['basis']
    factor1 = json.loads(K1_FACTOR.read_text())['basis']
    assert len(degree1) == len(factor1) == 5
    for j, (line, highest) in enumerate(zip(degree1, factor1)):
        value = ratio(projection(line, {(15,): 1}), highest_factor(highest))
        scales.append({'source_column': 2 + j, 'radical_degree': 1,
                       'radical_irrep_index': 0, 'factor_copy': j,
                       'primitive_to_unit_highest_numerator': value.numerator,
                       'primitive_to_unit_highest_denominator': value.denominator,
                       'highest_projection_cells_checked': len(highest_factor(highest))})

    grouped = [
        (2, K2, K2_FACTOR, 7),
        (3, K3, K3_FACTOR, 20),
        (4, K4, K4_FACTOR, 39),
    ]
    for degree, source_path, factor_path, start in grouped:
        source_report = json.loads(source_path.read_text())
        if degree == 2:
            scalar_by_type = []
            offset = 0
            for block in json.loads(factor_path.read_text())['source']:
                size = len(block['basis'])
                scalar_by_type.append([x['primitive_coefficients'] for x in
                                       source_report['blocks'][offset:offset + size]])
                offset += size
            assert offset == 13
        elif degree == 3:
            payload = json.loads(gzip.decompress(
                (ROOT / source_report['payload_path']).read_bytes()))['blocks']
            inputs.append(ROOT / source_report['payload_path'])
            scalar_by_type = [[], []]
            for block in payload:
                scalar_by_type[block['radical_irrep_index']].append(
                    block['primitive_coefficients'])
        else:
            scalar_by_type = []
            for shard in source_report['shards']:
                path = ROOT / shard['payload_path']
                inputs.append(path)
                payload = json.loads(gzip.decompress(path.read_bytes()))
                scalar_by_type.append([line['primitive_coefficients']
                                       for line in payload['lines']])
        factor = json.loads(factor_path.read_text())['source']
        radical = json.loads((BASE /
            f'coupled_vector_320_radical_highest_k{degree}_v1.json').read_text())['irreps']
        inputs.append(BASE / f'coupled_vector_320_radical_highest_k{degree}_v1.json')
        assert len(scalar_by_type) == len(factor) == len(radical)
        position = start
        for irrep, (scalar_lines, factor_block, high) in enumerate(
                zip(scalar_by_type, factor, radical)):
            sign = (-1) ** (degree * (degree - 1) // 2)
            functional = {tuple(sorted(15 - a for a in axes)): sign * value
                          for axes, value in high['basis_support']}
            assert len(scalar_lines) == len(factor_block['basis'])
            for j, (line, highest) in enumerate(zip(scalar_lines,
                                                    factor_block['basis'])):
                expected = highest_factor(highest)
                value = ratio(projection(line, functional), expected)
                scales.append({'source_column': position, 'radical_degree': degree,
                               'radical_irrep_index': irrep, 'factor_copy': j,
                               'primitive_to_unit_highest_numerator': value.numerator,
                               'primitive_to_unit_highest_denominator': value.denominator,
                               'highest_projection_cells_checked': len(expected)})
                position += 1
        assert position == start + sum(len(x) for x in scalar_by_type)
    assert len(scales) == 64
    assert all(index['source_line_ids'][x['source_column']]['radical_degree'] ==
               x['radical_degree'] for x in scales)

    module = json.loads(K5_MODULE.read_text())
    highest5 = json.loads((BASE / 'coupled_vector_320_radical_highest_k5_v1.json').read_text())['irreps']
    inputs.append(BASE / 'coupled_vector_320_radical_highest_k5_v1.json')
    degree5 = []
    for irrep, (shard, high) in enumerate(zip(module['shards'], highest5)):
        path = ROOT / shard['payload_path']
        inputs.append(path)
        payload = json.loads(gzip.decompress(path.read_bytes()))
        functional = {tuple(sorted(15 - a for a in axes)): value
                      for axes, value in high['basis_support']}
        ell = [sum(value * functional.get(tuple(axes), 0)
                   for axes, value in vector['support'])
               for vector in payload['accepted_lowering_vectors']]
        coordinates = [sum(Fraction(num, den) * ell[j]
                           for j, num, den in row)
                       for row in payload['gram_inverse_rows']]
        assert coordinates[0] in (-1, 1)
        assert all(value == 0 for value in coordinates[1:])
        degree5.append({'radical_irrep_index': irrep,
                        'weight_doubled': high['highest_weight'],
                        'raw_coevaluation_highest_sign': int(coordinates[0]),
                        'other_lowered_coordinates_nonzero': 0,
                        'dimension': shard['dimension']})
    report = {
        'schema': 'coupled-vector-320-scalar-row-normalization-k0-k5-v1',
        'passed': True,
        'primitive_source_scales_k0_k4': scales,
        'raw_degree5_coevaluation_highest_signs': degree5,
        'source_lines_normalized_k0_k4': len(scales),
        'normalization_rule': 'Divide each primitive source scalar by its primitive_to_unit_highest ratio. Target scalar coordinates are the same signed complemented radical-highest contractions used in the certified off-diagonal band producers. In this convention each normalized source line contracts to its factor highest vector, so the active diagonal is the independently certified factor map.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (*inputs, Path(__file__))},
        'boundary': 'Common scalar-row normalization for the first 64 source columns, plus raw coevaluation highest signs for degree five. This permits partial matrix assembly but does not yet construct all 393 columns, Fhat, odd16 or DVR valuations.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'normalized_source_columns': len(scales),
                      'k5_highest_signs': [x['raw_coevaluation_highest_sign']
                                           for x in degree5]}))


if __name__ == '__main__':
    main()
