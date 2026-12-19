#!/usr/bin/env python3
"""Exact degree-three active-diagonal intersection on parity-eligible old lines."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from certify_hook429_low_degree_mixed_null_relation_v1 import G, ZERO, kernel, primitive


ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
OLD_MATRIX = OLD / 'coupled_vector_320_full_scalar_active_diagonal_v1.json'
HOOK_MATRIX = BASE / 'hook429_k3_active_factor_v1.json'
INDEX = OLD / 'coupled_vector_320_full_scalar_band_index_v1.json'
PARITY = BASE / 'hook429_k3_scalar_image_parity_inventory_v1.json'
OUT = BASE / 'hook429_k3_parity_eligible_active_intersection_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank_mod(matrix, prime, imaginary_unit):
    rows = [[(z.r.numerator * pow(z.r.denominator, -1, prime) +
              imaginary_unit * z.i.numerator * pow(z.i.denominator, -1, prime)) % prime
             for z in row] for row in matrix]
    rank = 0
    for col in range(len(rows[0])):
        pivot = next((i for i in range(rank, len(rows)) if rows[i][col]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        inverse = pow(rows[rank][col], -1, prime)
        rows[rank] = [z * inverse % prime for z in rows[rank]]
        for i in range(rank + 1, len(rows)):
            factor = rows[i][col]
            if factor:
                rows[i] = [(a - factor * b) % prime
                           for a, b in zip(rows[i], rows[rank])]
        rank += 1
    return rank


def main():
    old_data = json.loads(OLD_MATRIX.read_text())
    hook_data = json.loads(HOOK_MATRIX.read_text())
    index = json.loads(INDEX.read_text())
    parity = json.loads(PARITY.read_text())
    assert all(row['passed'] for row in
               (old_data, hook_data, index, parity))
    assert parity['fourform_parity_allowed_channels'] == [
        21, 22, 25, 26, 32, 33, 35, 36]
    assert len(index['target_line_ids'][26:50]) == 24
    assert len(index['source_line_ids'][20:39]) == 19
    old = [[ZERO for _ in range(19)] for _ in range(24)]
    for row, col, real, imaginary, denominator in old_data['entries']:
        if 26 <= row < 50 and 20 <= col < 39:
            old[row - 26][col - 20] = G(
                Fraction(real, denominator), Fraction(imaginary, denominator))
    hook = [[ZERO for _ in range(24)] for _ in range(24)]
    offset = 0
    for block in hook_data['blocks']:
        values = block['coefficient_numerators']
        width = block['source_columns']
        assert width == block['target_rows'] == len(values)
        denominator = block['coefficient_denominator']
        for row, line in enumerate(values):
            assert len(line) == width
            for col, (real, imaginary) in enumerate(line):
                hook[offset + row][offset + col] = G(
                    Fraction(real, denominator),
                    Fraction(imaginary, denominator))
        offset += width
    assert offset == 24
    selected = parity['fourform_parity_allowed_channels']
    eligible = [[line[col - 20] for col in selected] for line in old]
    old_hook = [a + b for a, b in zip(old, hook)]
    eligible_hook = [a + b for a, b in zip(eligible, hook)]
    matrices = {'old': old, 'hook': hook, 'eligible': eligible,
                'old_plus_hook': old_hook,
                'eligible_plus_hook': eligible_hook}
    exact_ranks = {name: kernel(matrix)[0]
                   for name, matrix in matrices.items()}
    assert exact_ranks == {'old': 17, 'hook': 19, 'eligible': 7,
                           'old_plus_hook': 23,
                           'eligible_plus_hook': 22}
    intersection = exact_ranks['eligible'] + exact_ranks['hook'] - (
        exact_ranks['eligible_plus_hook'])
    assert intersection == 4
    eligible_nullity = len(selected) - exact_ranks['eligible']
    combined_nullity = len(selected) + 24 - exact_ranks['eligible_plus_hook']
    assert eligible_nullity == 1 and combined_nullity == 10
    _, _, null_basis = kernel(eligible_hook)
    selected_vectors = []
    projected_rank = 0
    for vector in null_basis:
        projected = [candidate[:len(selected)]
                     for candidate in selected_vectors] + [vector[:len(selected)]]
        next_rank = kernel([[candidate[j] for candidate in projected]
                            for j in range(len(selected))])[0]
        if next_rank > projected_rank:
            selected_vectors.append(vector)
            projected_rank = next_rank
    assert projected_rank == len(selected_vectors) == 5
    assert sum(not any(vector[len(selected):]) for vector in selected_vectors) == 1
    assert sum(any(vector[len(selected):]) for vector in selected_vectors) == 4
    primitive_candidates = []
    for vector in selected_vectors:
        normalized, _ = primitive(vector)
        assert all(not sum((coefficient * value for coefficient, value
                            in zip(row, normalized)), ZERO)
                   for row in eligible_hook)
        primitive_candidates.append({
            'old_coefficients': [[selected[j], int(value.r), int(value.i)]
                                 for j, value in enumerate(normalized[:len(selected)])
                                 if value],
            'hook_k3_local_coefficients': [[j, int(value.r), int(value.i)]
                                           for j, value in enumerate(normalized[len(selected):])
                                           if value],
        })
    assert sum(not row['hook_k3_local_coefficients']
               for row in primitive_candidates) == 1
    modular = {}
    for prime, imaginary_unit in ((65521, 24297), (65537, 256)):
        assert imaginary_unit * imaginary_unit % prime == prime - 1
        ranks = {name: rank_mod(matrix, prime, imaginary_unit)
                 for name, matrix in matrices.items()}
        assert ranks == exact_ranks
        modular[str(prime)] = ranks
    report = {
        'schema': 'hook429_k3_parity_eligible_active_intersection_v1',
        'passed': True,
        'radical_degree': 3,
        'target_rows': 24,
        'old_source_columns': 19,
        'hook_source_columns': 24,
        'parity_eligible_old_columns': selected,
        'exact_active_diagonal_ranks': exact_ranks,
        'eligible_old_hook_image_intersection_dimension': intersection,
        'eligible_old_active_kernel_dimension': eligible_nullity,
        'eligible_plus_hook_active_kernel_dimension': combined_nullity,
        'old_projection_rank_five_primitive_active_null_sections': primitive_candidates,
        'independent_modular_ranks': modular,
        'proof': 'The archived old 24-by-19 active-diagonal entries and the independently certified hook 14-by-14 plus 10-by-10 physical blocks are joined in their common radical-irrep order. Exact Gaussian-rational elimination gives ranks 7,19,22 for the parity-eligible old, hook, and combined images. Their image intersection therefore has dimension four. Two separate Gaussian prime-field reductions independently reproduce every reported rank.',
        'boundary': 'Active-diagonal leading-symbol intersection only. The null radical wedge into degree four, s-linear contraction, lower-degree correction couplings, old C_sigma source constraint, actual Fhat overlap and full regular mixed-kernel existence are not established.',
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in
                         (OLD_MATRIX, HOOK_MATRIX, INDEX, PARITY,
                          Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'intersection_dimension': intersection,
                      'exact_ranks': exact_ranks}))


if __name__ == '__main__':
    main()
