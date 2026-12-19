#!/usr/bin/env python3
"""Modular k5/36 correction-image preflight on the two j2 witnesses."""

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
    basis = {}
    for vector in columns:
        work = [value % prime for value in vector]
        for pivot in sorted(basis):
            scale = work[pivot]
            if scale:
                prior = basis[pivot]
                work = [(a - scale * b) % prime for a, b in zip(work, prior)]
        pivot = next((i for i, value in enumerate(work) if value), None)
        if pivot is not None:
            inv = pow(work[pivot], -1, prime)
            basis[pivot] = [(value * inv) % prime for value in work]
    return len(basis)


def main():
    mod_path = BASE / 'theta12_sparse_kernel_k5_36_p65521.bin'
    mod = read_mod(mod_path)
    prime = mod['prime']
    assert prime == 65521 and mod['nullity'] == 34
    columns = highest.columns_at_weight(5, highest.TARGETS['36'])
    assert len(columns) == mod['width'] == 181748
    index = {key: i for i, key in enumerate(columns)}
    operators, dependent = extops.basis('36')
    linear = defaultdict(lambda: [0, 0])
    queries = {}
    for target, offset in [('16', 0), ('128', 72)]:
        Q, count, sector, _ = adj.query(5, '36', '36', 4, target)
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
        BASE / 'theta12_sparse_kernel_k5_36.bin',
        BASE / 'theta12_sparse_kernel_k5_36.json',
        BASE / 'theta11_pair_j4_16.json',
        BASE / 'theta11_pair_j4_128.json',
        witness_path,
    ]}
    out = {
        'schema': 'theta12_k5_36_mod_j4_preflight_v1',
        'passed': True,
        'boundary': 'One-prime modular correction-image triage only. It cannot certify rational membership, rational nonmembership, exact highest basis or a first lift. Other k5 external branches and alternative lower corrections remain open.',
        'prime': prime,
        'source_weight_columns': mod['width'],
        'source_modular_rank': mod['rank'],
        'source_modular_nullity': mod['nullity'],
        'target_real_rows': 356,
        'query': queries,
        'distinct_source_target_action_cells': len(linear),
        'k5_36_image_rank': image_rank,
        'plus_first_witness_rank': with_first,
        'plus_both_witnesses_rank': with_both,
        'image_nonzero_columns': sum(any(vector) for vector in image),
        'bindings': bindings,
    }
    path = BASE / 'theta12_k5_36_mod_j4_preflight.json'
    path.write_text(json.dumps(out, sort_keys=True, indent=2) + '\n')
    print(path, digest(path), image_rank, with_first, with_both)


if __name__ == '__main__':
    main()
