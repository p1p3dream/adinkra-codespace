#!/usr/bin/env python3
"""Exact 20-coordinate frozen defect class in the verified gauge-preserving Hom space."""
from fractions import Fraction
from pathlib import Path
import hashlib
import json

from reduce_p04_frozen_defect_multiplicity import fraction_text, gauge_rref

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'docs/11d-offshell-work/P04/charge-channels-20261030'
SAMPLED = json.loads((BASE / 'sampled-gauge-descent.json').read_text())
REDUCTION = json.loads((BASE / 'frozen-defect-multiplicity.json').read_text())
GPU = json.loads((BASE / 'p04-full-descent.json').read_text())
assert GPU['modes'][0]['covered'] == 386580480 and GPU['modes'][0]['bad_cells'] == 0


def coordinates(vectors, value, pivot_columns):
    width = len(value)
    free = [i for i in range(width) if i not in pivot_columns]
    assert len(free) == len(vectors)
    result = [value[col] / Fraction(vectors[i][col]) for i, col in enumerate(free)]
    assert all(value[j] == sum(result[i] * vectors[i][j] for i in range(len(vectors)))
               for j in range(width))
    return result


def main():
    groups = []
    for sampled, reduced in zip(SAMPLED['results'], REDUCTION['groups']):
        grade = sampled['grade']
        assert grade == reduced['charge_form_degree']
        vectors = sampled['candidate_integer_kernel']
        pivots = sampled['pivot_columns']
        frozen = [Fraction(x) for x in reduced['frozen_numerator_coordinates']]
        left = [Fraction(x) for x in reduced['gauge_left_coordinates']]
        right = [Fraction(x) for x in reduced['gauge_right_coordinates']]
        frozen_coordinates = coordinates(vectors, frozen, pivots)
        gauge_coordinates = [coordinates(vectors, left, pivots), coordinates(vectors, right, pivots)]
        gauge_rows, gauge_pivots = gauge_rref(gauge_coordinates)
        quotient = list(frozen_coordinates)
        removed = []
        for row, pivot in zip(gauge_rows, gauge_pivots):
            factor = quotient[pivot]
            removed.append(factor)
            quotient = [x - factor * y for x, y in zip(quotient, row)]
        assert all(quotient[p] == 0 for p in gauge_pivots)
        assert all(frozen_coordinates[i] == quotient[i] + sum(removed[j] * gauge_rows[j][i]
                                                                 for j in range(2))
                   for i in range(len(vectors)))
        complement = [i for i in range(len(vectors)) if i not in gauge_pivots]
        groups.append({'charge_form_degree': grade,
                       'unrestricted_hom_dimension': reduced['basis_dimension'],
                       'gauge_preserving_dimension': len(vectors),
                       'gauge_valued_dimension': 2,
                       'quotient_dimension': len(complement),
                       'gauge_pivots_in_kernel_basis': gauge_pivots,
                       'kernel_basis_in_37_map_coordinates': vectors,
                       'quotient_basis_kernel_indices': complement,
                       'frozen_numerator_kernel_coordinates': [fraction_text(x) for x in frozen_coordinates],
                       'frozen_numerator_quotient_coordinates': [fraction_text(quotient[i]) for i in complement],
                       'class_nonzero': any(quotient)})
    assert [g['gauge_preserving_dimension'] for g in groups] == [7, 9, 10]
    assert [g['quotient_dimension'] for g in groups] == [5, 7, 8]
    assert all(g['class_nonzero'] for g in groups)
    receipt = {'schema': 'offshell11-p04-frozen-degree1-gauge-preserving-quotient-v1',
               'sampled_kernel_sha256': hashlib.sha256((BASE / 'sampled-gauge-descent.json').read_bytes()).hexdigest(),
               'full_gpu_check_sha256': hashlib.sha256((BASE / 'p04-full-descent.json').read_bytes()).hexdigest(),
               'frozen_coordinate_sha256': hashlib.sha256((BASE / 'frozen-defect-multiplicity.json').read_bytes()).hexdigest(),
               'total_unrestricted_hom_dimension': 37,
               'total_gauge_preserving_dimension': 26,
               'total_gauge_valued_dimension': 6,
               'total_gauge_preserving_quotient_dimension': 20,
               'normalization': 'frozen defect charge-channel coefficients are the reported integer numerator divided by 32',
               'groups': groups,
               'scope': 'complete homogeneous degree-one fermion endomorphism classes for the frozen field-level gauge presentation in the complexified internal Lorentz category; not an auxiliary or full off-shell construction'}
    (BASE / 'final-degree1-quotient.json').write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(json.dumps([{'grade': g['charge_form_degree'], 'preserving': g['gauge_preserving_dimension'],
                       'quotient': g['quotient_dimension'],
                       'frozen_nonzero': g['class_nonzero']} for g in groups], sort_keys=True))


if __name__ == '__main__':
    main()
