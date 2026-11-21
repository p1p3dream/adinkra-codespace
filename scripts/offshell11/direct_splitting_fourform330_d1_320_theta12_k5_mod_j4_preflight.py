#!/usr/bin/env python3
"""Modular k5 correction-image preflight on two j2 witnesses."""

import argparse
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta12_adjoint_sector as adj
import direct_splitting_fourform330_d1_320_theta12_source_highest as highest
import direct_splitting_fourform330_d1_320_theta10_adjoint_preflight as extops
from direct_splitting_fourform330_d1_320_sparse_kernel_reconstruct import read_mod

BASE = Path('results/direct_splitting_fourform330_d1_20261031')


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def finite(value, prime):
    value = Fraction(value)
    assert value.denominator % prime
    return value.numerator * pow(value.denominator, -1, prime) % prime


def rank(columns, prime):
    if not columns:
        return 0
    rows = len(columns[0])
    assert all(len(column) == rows for column in columns)
    matrix = [[column[row] % prime for column in columns] for row in range(rows)]
    pivot_row = 0
    for col in range(len(columns)):
        pivot = next((row for row in range(pivot_row, rows) if matrix[row][col]), None)
        if pivot is None:
            continue
        matrix[pivot_row], matrix[pivot] = matrix[pivot], matrix[pivot_row]
        inv = pow(matrix[pivot_row][col], -1, prime)
        for row in range(pivot_row + 1, rows):
            factor = matrix[row][col] * inv % prime
            if factor:
                matrix[row][col:] = [(a - factor * b) % prime
                                     for a, b in zip(matrix[row][col:], matrix[pivot_row][col:])]
        pivot_row += 1
        if pivot_row == rows:
            break
    return pivot_row


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('label', choices=('36', '84', '126'))
    parser.add_argument('branch', choices=('36', '84p', '84n', '126'))
    parser.add_argument('--prime', type=int, default=65521, choices=(65519,65521))
    args = parser.parse_args()
    assert (args.label == '84' and args.branch in ('84p', '84n')) or (
        args.label != '84' and args.branch == args.label)
    mod_path = BASE / f'theta12_sparse_kernel_k5_{args.label}_p{args.prime}.bin'
    mod = read_mod(mod_path)
    prime = mod['prime']
    expected = {'36': 34, '84': 47, '126': 55}[args.label]
    assert prime == args.prime and mod['nullity'] == expected
    columns = highest.columns_at_weight(5, highest.TARGETS[args.label])
    assert len(columns) == mod['width']
    index = {key: i for i, key in enumerate(columns)}
    operators, dependent = extops.basis(args.label)
    linear = defaultdict(lambda: [0, 0])
    queries = {}
    for target, offset in [('16', 0), ('128', 72)]:
        Q, count, sector, _ = adj.query(5, args.label, args.branch, 4, target)
        assert sector['paired_invariant_target_dimension'] == (72 if target == '16' else 106)
        queries[target] = {'original_terms': count,
                           'distinct_abstract_query_keys': sum(map(len, Q.values()))}
        for ext, by_key in Q.items():
            for key, rows in by_key.items():
                for path, opfactor in operators[ext].items():
                    for prior, orientation in adj.adjoint_word(key, path).items():
                        source = index.get(prior)
                        if source is None:
                            continue
                        factor = finite(opfactor * orientation, prime)
                        for rowid, (real, imaginary) in rows.items():
                            location = (source, offset + rowid)
                            pair = linear[location]
                            pair[0] = (pair[0] + factor * finite(real, prime)) % prime
                            pair[1] = (pair[1] + factor * finite(imaginary, prime)) % prime
    image = [[0] * 356 for _ in mod['vectors']]
    for (source, row), (real, imaginary) in linear.items():
        if not (real or imaginary):
            continue
        for copy, vector in enumerate(mod['vectors']):
            value = vector[source]
            if value:
                image[copy][2 * row] = (image[copy][2 * row] + real * value) % prime
                image[copy][2 * row + 1] = (image[copy][2 * row + 1] + imaginary * value) % prime
    witness_path = BASE / 'theta12_j4_two_j2_witnesses.json'
    witness = json.loads(witness_path.read_text())
    defects = []
    for fixed in range(2):
        vector = []
        for target in ['16', '128']:
            for pair in witness['sectors'][target]['outputs'][fixed]:
                vector.extend(finite(Fraction(*component), prime) for component in pair)
        assert len(vector) == 356
        defects.append(vector)
    image_rank = rank(image, prime)
    with_first = rank(image + defects[:1], prime)
    with_both = rank(image + defects, prime)
    bindings = {str(path): digest(path) for path in [
        mod_path,
        BASE / f'theta12_sparse_kernel_k5_{args.label}.bin',
        BASE / f'theta12_sparse_kernel_k5_{args.label}.json',
        BASE / 'theta11_pair_j4_16.json',
        BASE / 'theta11_pair_j4_128.json',
        witness_path,
    ]}
    out = {
        'schema': 'theta12_k5_mod_j4_preflight_v1',
        'passed': True,
        'boundary': 'One-prime modular correction-image triage only. It cannot certify rational membership, rational nonmembership, exact highest basis or a first lift. Other k5 external branches and alternative lower corrections remain open.',
        'prime': prime,
        'external_type': args.label,
        'physical_branch': args.branch,
        'source_weight_columns': mod['width'],
        'source_modular_rank': mod['rank'],
        'source_modular_nullity': mod['nullity'],
        'target_real_rows': 356,
        'query': queries,
        'distinct_source_target_action_cells': len(linear),
        'k5_branch_image_rank': image_rank,
        'plus_first_witness_rank': with_first,
        'plus_both_witnesses_rank': with_both,
        'image_nonzero_columns': sum(any(vector) for vector in image),
        'image_columns_mod': image,
        'defect_columns_mod': defects,
        'bindings': bindings,
    }
    path = BASE / (f'theta12_k5_{args.branch}_mod_j4_image_v2.json'
                   if args.prime == 65521 else
                   f'theta12_k5_{args.branch}_mod_j4_image_p{args.prime}_v1.json')
    path.write_text(json.dumps(out, sort_keys=True, indent=2) + '\n')
    print(path, digest(path), image_rank, with_first, with_both)


if __name__ == '__main__':
    main()
