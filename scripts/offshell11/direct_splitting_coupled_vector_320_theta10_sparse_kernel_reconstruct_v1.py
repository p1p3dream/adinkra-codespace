#!/usr/bin/env python3
"""CRT reconstruction and exact raising residual for vector-parent theta-ten sources."""

import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_sparse_kernel_reconstruct as old
import direct_splitting_fourform330_d1_320_theta10_source_highest as highest
import direct_splitting_coupled_vector_320_lowtype_highest_v1 as low

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
CHAR = BASE/'coupled_vector_320_theta10_character_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('k', type=int, choices=(4, 5))
    parser.add_argument('label', choices=('scalar', 'vector9'))
    parser.add_argument('primes', type=int, nargs='+')
    args = parser.parse_args()
    assert len(args.primes) >= 2 and len(set(args.primes)) == len(args.primes)
    stem = f'coupled_vector_320_theta10_sparse_kernel_k{args.k}_{args.label}_v1'
    export = BASE/f'{stem}.json'
    matrix = BASE/f'{stem}.bin'
    ex = json.loads(export.read_text())
    assert ex['passed'] and ex['binary_sha256'] == sha(matrix)
    mod_paths = [BASE/f'{stem}_p{prime}.bin' for prime in args.primes]
    mods = [old.read_mod(path) for path in mod_paths]
    first = mods[0]
    for other in mods[1:]:
        assert (other['width'], other['rank'], other['nullity'], other['rows'], other['free']) == (
            first['width'], first['rank'], first['nullity'], first['rows'], first['free'])
    assert first['width'] == ex['weight_columns'] and first['rows'] == ex['raising_rows']
    residues = [list(vector) for vector in first['vectors']]
    modulus = first['prime']
    for other in mods[1:]:
        inverse = pow(modulus, -1, other['prime'])
        for vector, residue in zip(other['vectors'], residues):
            for index, (prior, new) in enumerate(zip(residue, vector)):
                residue[index] = prior+modulus*(((new-prior)*inverse)%other['prime'])
        modulus *= other['prime']
    columns = highest.columns_at_weight(args.k, low.TARGETS[args.label])
    assert len(columns) == first['width']
    basis, supports = [], []
    max_coefficient = max_denominator = 0
    max_numerator = max_reduced_denominator = 0
    for free, residue in zip(first['free'], residues):
        rational = [old.rational_reconstruct(value, modulus) for value in residue]
        max_numerator = max(max_numerator, max(abs(x.numerator) for x in rational))
        max_reduced_denominator = max(max_reduced_denominator, max(x.denominator for x in rational))
        denominator = math.lcm(*(x.denominator for x in rational))
        integers = [int(x*denominator) for x in rational]
        divisor = math.gcd(*integers)
        integers = [x//divisor for x in integers]
        assert integers[free] > 0
        basis.append(integers)
        supports.append(sum(bool(x) for x in integers))
        max_coefficient = max(max_coefficient, max(map(abs, integers)))
        max_denominator = max(max_denominator, denominator)
    exact_check = old.exact_residual(matrix, basis)
    assert len(basis) == first['width']-first['rank'] == ex['expected_nullity']
    character = json.loads(CHAR.read_text())
    assert character['passed']
    entry = character['theta10_vector_by_radical_degree'][args.k]
    assert len(basis) == entry['scalar_copies' if args.label == 'scalar' else 'vector9_copies']
    assert 2*max_numerator*max_reduced_denominator < modulus
    for i, free in enumerate(first['free']):
        assert basis[i][free] and all(basis[j][free] == 0 for j in range(len(basis)) if j != i)
    encoded = [[[list(radical), list(active), coefficient]
                for (radical, active), coefficient in zip(columns, vector) if coefficient]
               for vector in basis]
    output = BASE/f'coupled_vector_320_theta10_highest_k{args.k}_{args.label}_v1.json'
    assert not output.exists()
    report = {
        'schema': 'coupled-vector-320-theta10-fast-highest-v1',
        'passed': True, 'radical_degree': args.k, 'external_type': args.label,
        'weight_columns': first['width'], 'raising_rows': first['rows'],
        'rank': first['rank'], 'multiplicity': len(basis), 'basis': encoded,
        'basis_supports': supports,
        'max_primitive_coefficient': max_coefficient,
        'max_rational_denominator': max_denominator,
        'crt_modulus': modulus, 'max_reduced_numerator': max_numerator,
        'max_reduced_denominator': max_reduced_denominator,
        'exact_raising_residual': exact_check, 'free_columns': first['free'],
        'proof': 'Exact independent basis plus modular rank lower bound certifies characteristic-zero kernel completeness.',
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in
                     (export, matrix, *mod_paths, CHAR, Path(__file__), Path(old.__file__))},
        'boundary': 'Abstract highest source only. Physical vector transport, selected mixed fourth-order images and full-coordinate repair remain separate.',
    }
    output.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(output.relative_to(ROOT)), 'sha256': sha(output),
                      'rank': first['rank'], 'multiplicity': len(basis),
                      'supports': supports, 'max_coefficient': max_coefficient}), flush=True)


if __name__ == '__main__':
    main()
