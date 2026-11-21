#!/usr/bin/env python3
"""Certify exact nuisance and joined ranks in the prior 428-row gate."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import shutil
import sys

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta12_six_relaxed_exact_v1 as exact


def read(name):
    path = BASE / name
    value = json.loads(path.read_text())
    assert value['passed'], name
    return value


def q(value):
    return Fraction(*value) if isinstance(value, list) else Fraction(value)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def independent_row_indices(columns, prime):
    basis = {}
    chosen = []
    width = len(columns)
    for row in range(len(columns[0])):
        vector = [column[row].numerator *
                  pow(column[row].denominator, -1, prime) % prime
                  for column in columns]
        for pivot in sorted(basis):
            if vector[pivot]:
                scale = vector[pivot]
                vector = [(value - scale * other) % prime
                          for value, other in zip(vector, basis[pivot])]
        pivot = next((index for index, value in enumerate(vector) if value), None)
        if pivot is not None:
            scale = pow(vector[pivot], -1, prime)
            basis[pivot] = [value * scale % prime for value in vector]
            chosen.append(row)
    return chosen


def prove_span(name, columns, pivot_columns, pivot_rows):
    width = len(pivot_columns)
    nonpivot = [index for index in range(len(columns))
                if index not in set(pivot_columns)]
    assert len(pivot_rows) == width
    matrix = [[columns[column][row] for column in pivot_columns]
              for row in pivot_rows]
    rhs = [[columns[column][row] for column in nonpivot]
           for row in pivot_rows]
    input_path = BASE / f'theta12_prior_selected_{name}_rank_input_v1.tsv'
    output_path = BASE / f'theta12_prior_selected_{name}_rank_output_v1.tsv'
    exact.write_problem(input_path, matrix, rhs)
    solution = exact.solve(input_path, output_path)
    maximum_support = 0
    for right, column in enumerate(nonpivot):
        active = [(pivot_columns[index], solution[index][right])
                  for index in range(width) if solution[index][right]]
        maximum_support = max(maximum_support, len(active))
        for row in range(len(columns[0])):
            assert columns[column][row] == sum(
                scale * columns[pivot][row] for pivot, scale in active), (name, column, row)
    return {'rank': width, 'pivot_columns': pivot_columns,
            'pivot_rows': pivot_rows,
            'nonpivot_columns_verified': len(nonpivot),
            'full_row_span_checks': len(nonpivot) * len(columns[0]),
            'maximum_nonpivot_basis_support': maximum_support,
            'input_sha256': digest(input_path),
            'output_sha256': digest(output_path)}


def main():
    assert shutil.disk_usage(ROOT).free >= 15 * 2**30
    nuisance_path = BASE / 'theta12_j6_j8_fixed2_joint_matrix_v1.json'
    source_path = BASE / 'theta12_j6_j8_whole38_joint_matrix_v1.json'
    pivot_path = BASE / 'theta12_j6_j8_whole38_kernel_input_v1.json'
    kernel_path = BASE / 'theta12_j6_j8_whole38_exact_selected_kernel_v1.json'
    modular_path = BASE / 'theta12_j6_j8_whole38_joint_mod_v1.json'
    nuisance = read(nuisance_path.name)
    source = read(source_path.name)
    pivots = read(pivot_path.name)
    kernel = read(kernel_path.name)
    modular = read(modular_path.name)
    corrections = [[q(value) for value in row]
                   for row in nuisance['nuisance_columns']]
    sources = [[q(value) for value in row]
               for row in source['source_columns']]
    assert len(corrections) == 235 and len(sources) == 38
    assert all(len(row) == 428 for row in corrections + sources)
    joined = corrections + sources
    joined_pivots = pivots['pivot_domain_columns']
    joined_rows = pivots['pivot_target_rows']
    assert len(joined_pivots) == len(joined_rows) == 194
    nuisance_pivots = [index for index in joined_pivots if index < 235]
    assert len(nuisance_pivots) == 174
    nuisance_rows = independent_row_indices(
        [corrections[index] for index in nuisance_pivots], 65521)
    assert len(nuisance_rows) == 174
    for prime in (65521, 65537, 65539):
        ranks = modular['modular_ranks'][str(prime)]
        assert ranks['nuisance'] == 174 and ranks['joined'] == 194
    print('NUISANCE RANK INPUT 174x174+61', flush=True)
    nuisance_proof = prove_span('nuisance', corrections,
                                nuisance_pivots, nuisance_rows)
    print('NUISANCE RANK EXACT', nuisance_proof['rank'], flush=True)
    joined_proof = prove_span('joined', joined, joined_pivots, joined_rows)
    print('JOINED RANK EXACT', joined_proof['rank'], flush=True)
    source_kernel_dimension = 38 - (joined_proof['rank'] - nuisance_proof['rank'])
    assert source_kernel_dimension == 18
    assert len(kernel['source_component_sparse_rows']) == 18
    # The saved 18 source rows have distinct unit free coordinates, hence are
    # independent in the source projection; their exact 428-row residuals
    # already vanish in the separately bound kernel receipt.
    report = {'schema': 'strict330-prior428-selected-source-kernel-completeness-v1',
              'passed': True, 'target_rows': 428,
              'nuisance': nuisance_proof, 'joined': joined_proof,
              'source_domain_dimension': 38,
              'complete_projected_source_kernel_dimension': source_kernel_dimension,
              'independent_saved_kernel_vectors': 18,
              'rank_lower_bound_primes': [65521, 65537, 65539],
              'scope': 'Exact characteristic-zero completeness of the 18 saved source projections for the prior selected 428-row necessary gate. Full-row rational span certificates establish correction rank174 and joined rank194; three modular nonzero minors give lower bounds. The 18 saved independent zero vectors therefore span the projected source kernel. This does not make the selected rows a sufficient full first-lift test or establish C_sigma/Fhat/physical survival.',
              'bindings': {str(path.relative_to(ROOT)): digest(path)
                           for path in (nuisance_path, source_path, pivot_path,
                                        kernel_path, modular_path,
                                        Path(__file__))}}
    output = BASE / 'theta12_prior428_selected_kernel_completeness_v1.json'
    assert not output.exists()
    output.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(output.relative_to(ROOT), digest(output), flush=True)


if __name__ == '__main__':
    main()
