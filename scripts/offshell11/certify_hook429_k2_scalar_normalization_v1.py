#!/usr/bin/env python3
"""Pin degree-two hook scalar lines to unit factor-highest contractions."""

import hashlib
import json
import math
from collections import defaultdict
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
SOURCE = BASE / 'hook429_k2_scalar_basis_v1.json'
HIGHEST = BASE / 'hook429_k2_even_highest_v1.json'
RADICAL = OLD / 'coupled_vector_320_radical_highest_k2_v1.json'
CONTRACTION = BASE / 'hook429_k2_k1_contraction_v1.json'
OUT = BASE / 'hook429_k2_scalar_normalization_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    source = json.loads(SOURCE.read_text())
    highest = json.loads(HIGHEST.read_text())
    radical = json.loads(RADICAL.read_text())
    contraction = json.loads(CONTRACTION.read_text())
    assert all(x['passed'] for x in (source, highest, radical, contraction))
    assert contraction['shape'] == [8, 16]
    scales = []
    position = 0
    for block, rad in zip(highest['blocks'], radical['irreps']):
        assert block['weight_doubled'] == rad['highest_weight']
        functional = {tuple(sorted(15 - a for a in axes)): -value
                      for axes, value in rad['basis_support']}
        for high in block['basis']:
            actual = defaultdict(int)
            for hook, kind, axes, radical_pair, value in source['lines'][position]['records']:
                actual[(tuple(hook), kind, tuple(axes))] += (
                    value * functional.get(tuple(radical_pair), 0))
            actual = {key: value for key, value in actual.items() if value}
            expected = {(tuple(hook), kind, tuple(axes)): value
                        for hook, kind, axes, value in high}
            assert set(actual) == set(expected)
            ratios = {Fraction(actual[key], value) for key, value in expected.items()}
            assert len(ratios) == 1
            scale = ratios.pop()
            assert scale
            scales.append(scale)
            position += 1
    assert position == 16
    primitive_den = contraction['coefficient_denominator']
    normalized = [[Fraction(real, primitive_den) / scales[col]
                   for col, (real, imag) in enumerate(row)]
                  for row in contraction['coefficient_numerators']]
    assert all(imag == 0 for row in contraction['coefficient_numerators']
               for real, imag in row)
    denominator = math.lcm(*(value.denominator for row in normalized for value in row))
    numerators = [[int(value * denominator) for value in row] for row in normalized]
    report = {
        'schema': 'hook429_k2_scalar_normalization_v1', 'passed': True,
        'source_columns': 16,
        'primitive_to_unit_highest': [[z.numerator, z.denominator] for z in scales],
        'highest_projection_cells_checked': [len(line) for block in highest['blocks']
                                             for line in block['basis']],
        'normalized_k2_to_k1_contraction_denominator': denominator,
        'normalized_k2_to_k1_contraction_numerators': numerators,
        'normalization_rule': 'Divide each primitive degree-two hook scalar line by its signed complemented radical-highest projection ratio. Its active diagonal is then the independently certified k2 factor-highest map. The first-s contraction columns are divided by the same ratios.',
        'boundary': 'Complete unit-highest source normalization and first-s contraction coordinates for hook k2. The k2-to-k3 wedge and full mixed regular kernel remain separate.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (SOURCE, HIGHEST, RADICAL, CONTRACTION, Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'scales': [int(z) for z in scales],
                      'contraction_denominator': denominator}))


if __name__ == '__main__':
    main()
