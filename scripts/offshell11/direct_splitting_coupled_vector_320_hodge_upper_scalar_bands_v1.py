#!/usr/bin/env python3
"""Transport certified lower scalar off-diagonal bands to Hodge-framed upper degrees."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
INDEX = BASE / 'coupled_vector_320_full_scalar_band_index_v1.json'
HODGE = BASE / 'coupled_vector_320_radical_hodge_band_duality_v1.json'
OUT = BASE / 'coupled_vector_320_hodge_upper_scalar_bands_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_band(kind, source_degree, target_degree, target_types):
    path = BASE / (f'coupled_vector_320_full_scalar_{kind}_k{source_degree}_'
                   f'k{target_degree}_v1.json')
    data = json.loads(path.read_text())
    assert data['passed']
    columns = data.get('source_column_coordinates_by_radical_type',
                       data.get('source_column_coordinates'))
    assert len(columns) == data['shape'][1]
    matrix = [[Fraction(0) for _ in columns]
              for _ in range(data['shape'][0])]
    for col, channels in enumerate(columns):
        if isinstance(channels, list):
            assert len(channels) == len(target_types)
            flat = [value for channel in channels
                    for value in (Fraction(x, channel['denominator'])
                                  for x in channel['numerator'])]
        else:
            flat = [Fraction(x, channels['denominator'])
                    for x in channels['numerator']]
        assert len(flat) == data['shape'][0]
        for row, value in enumerate(flat):
            matrix[row][col] = value
    return path, matrix


def signatures(index, degree, kind):
    ids = index['source_line_ids'] if kind == 'source' else index['target_line_ids']
    return [(tuple(x['radical_weight_doubled']), x['factor_highest_copy'])
            for x in ids if x['radical_degree'] == degree]


def main():
    index = json.loads(INDEX.read_text())
    hodge = json.loads(HODGE.read_text())
    assert index['passed'] and hodge['passed']
    degrees = index['by_radical_degree']
    for k in range(17):
        assert signatures(index, k, 'source') == signatures(index, 16-k, 'source')
        assert signatures(index, k, 'target') == signatures(index, 16-k, 'target')
    inputs = [INDEX, HODGE]
    bands = []
    for kind, source_degrees in (('wedge', range(5)),
                                 ('contraction', range(1, 5))):
        for low_source in source_degrees:
            low_target = low_source + (1 if kind == 'wedge' else -1)
            high_source = 16 - low_source
            high_target = 16 - low_target
            high_kind = 'contraction' if kind == 'wedge' else 'wedge'
            sign = (-1) ** (low_source + 1 if kind == 'wedge' else low_source)
            target_types = []
            last = None
            for line in index['target_line_ids']:
                if line['radical_degree'] == low_target:
                    weight = tuple(line['radical_weight_doubled'])
                    if weight != last:
                        target_types.append(weight)
                        last = weight
            path, matrix = read_band(kind, low_source, low_target, target_types)
            inputs.append(path)
            assert len(matrix) == degrees[high_target]['target_rows']
            assert len(matrix[0]) == degrees[high_source]['source_columns']
            entries = []
            for row, values in enumerate(matrix):
                for col, value in enumerate(values):
                    if value:
                        z = sign * value
                        entries.append([degrees[high_target]['target_row_start'] + row,
                                        degrees[high_source]['source_column_start'] + col,
                                        z.numerator, z.denominator])
            bands.append({'source_degree': high_source,
                          'target_degree': high_target,
                          'kind': high_kind,
                          'source_low_band': path.name,
                          'hodge_transport_sign': sign,
                          'shape': [len(matrix), len(matrix[0])],
                          'nonzero_entries': len(entries),
                          'entries': entries})
    assert len(bands) == 9
    report = {
        'schema': 'coupled-vector-320-hodge-upper-scalar-bands-v1',
        'passed': True,
        'basis_convention': 'The upper source scalar basis is id_externalphysical tensor H of the lower primitive source basis; the upper target coordinate is the H-transport of the lower highest-contraction coordinate. Thus all transport signs are exact constants, not unproved comparisons to separately primitive upper bases.',
        'bands': bands,
        'completed_upper_wedge_bands': 4,
        'completed_upper_contraction_bands': 5,
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in inputs
                         + [Path(__file__)]},
        'boundary': 'Nine upper scalar off-diagonal bands follow algebraically in the explicitly Hodge-transported basis from the verified lower bands. This does not reconcile the diagonal or Fhat row normalization or complete the seven remaining middle/lower off-diagonal bands.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'bands': len(bands),
                      'nonzero_entries': sum(x['nonzero_entries'] for x in bands)}))


if __name__ == '__main__':
    main()
