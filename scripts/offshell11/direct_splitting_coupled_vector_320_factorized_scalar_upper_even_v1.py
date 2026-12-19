#!/usr/bin/env python3
"""Full even-degree upper scalar bands without materializing scalar tensors."""

import collections
import gzip
import hashlib
import itertools
import json
import sys
import struct
from fractions import Fraction
from math import lcm
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_full_scalar_source_k4_v1 as lowering
import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator
import direct_splitting_coupled_vector_320_source_spinor_factor_physical_v1 as source_frame
import direct_splitting_coupled_vector_320_even_factor_degree4_physical_v1 as even_frame
import p06_grade24_h3_type768_highest_gate as spinor
import p06_grade24_h3_type768_physical_source as physical

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
DEGREE = int(sys.argv[1])
assert DEGREE in (10,12,14,16)
RADICAL = BASE / f'coupled_vector_320_radical_module_k{DEGREE}_v1.json'
COUPLINGS = BASE / f'coupled_vector_320_factorized_radical_k{DEGREE}_bands_v1.json'
FACTOR = BASE / 'coupled_vector_320_full_factor_highest_v1.json'
TARGET = BASE / 'coupled_vector_320_full_odd_factor_physical_v1.json'
INDEX = BASE / 'coupled_vector_320_full_scalar_band_index_v1.json'
OUT = BASE / f'coupled_vector_320_factorized_scalar_k{DEGREE}_bands_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    module = json.loads(RADICAL.read_text())
    couplings = json.loads(COUPLINGS.read_text())
    factor = json.loads(FACTOR.read_text())['factors']['source_external_physical_even']
    target = {tuple(x['weight_doubled']): x for x in
              json.loads(TARGET.read_text())['target']}
    index = json.loads(INDEX.read_text())
    assert module['passed'] and couplings['passed'] and index['passed']
    assert len(module['shards']) == len(couplings['source_irrep_shards'])
    assert module['radical_degree'] == couplings['source_degree'] == DEGREE
    source_count = index['by_radical_degree'][DEGREE]['source_columns']
    wedge_rows = (index['by_radical_degree'][DEGREE+1]['target_rows']
                  if DEGREE < 16 else 0)
    contraction_rows = index['by_radical_degree'][DEGREE-1]['target_rows']
    frame = json.loads(even_frame.FRAME.read_text())
    n = even_frame.gaussian(frame['vector_inverse_numerator'])
    w = even_frame.bridge.wedge3(n)
    triples = list(itertools.combinations(range(9), 3))
    triple_index = {axes: j for j, axes in enumerate(triples)}
    pairs = list(itertools.combinations(range(9), 2))
    even_options_cache = {}

    def even_options(kind, axes):
        key = kind, axes
        if key not in even_options_cache:
            if kind == '84':
                options = [(44+j, w[triple_index[axes], j])
                           for j in range(84) if w[triple_index[axes], j]]
            else:
                assert kind == '44'
                a, b = axes
                matrix = (2*np.outer(n[a],n[a]) if a == b else
                          np.outer(n[a],n[b]) + np.outer(n[b],n[a]))
                options = ([(j, matrix[j,j]) for j in range(8) if matrix[j,j]]
                           + [(8+j, matrix[x,y]) for j,(x,y) in enumerate(pairs)
                              if matrix[x,y]])
            even_options_cache[key] = options
        return even_options_cache[key]

    _, charge, gamma, metric, dual = operator.frame()
    projected_cache = {}
    exterior_cache = {}

    def projected(kind, axes):
        key = kind, axes
        if key not in projected_cache:
            if kind == 'form':
                _, raw = operator.jet.matrices(gamma, charge, metric, axes)
            else:
                raw = [np.zeros((32, 32), np.complex128)
                       for _ in range(11)]
                raw[axes[0]] = charge.astype(np.complex128)
            projected_cache[key], _ = operator.jet.project(raw, dual, metric)
        return projected_cache[key]

    target_cache = {}
    for shard in couplings['source_irrep_shards']:
        payload = json.loads(gzip.decompress(
            (ROOT / shard['payload_path']).read_bytes()))
        for channel in payload['channels']:
            if not channel['nonzero_couplings']:
                continue
            weight = tuple(channel['target_weight_doubled'])
            if weight in target_cache:
                continue
            if weight not in target:
                target_cache[weight] = (None, None)
                continue
            block = target[weight]
            basis = np.zeros((11 * 32 * 128, len(block['lines'])),
                             dtype=np.complex128)
            for col, line in enumerate(block['lines']):
                for axis, alpha, physical_index, real, imag in line['records']:
                    basis[(axis * 32 + alpha) * 128 + physical_index, col] += (
                        complex(real, imag))
            rows = []
            for row in range(basis.shape[0]):
                if np.any(basis[row]) and np.linalg.matrix_rank(
                        basis[rows + [row]]) > len(rows):
                    rows.append(row)
                    if len(rows) == basis.shape[1]:
                        break
            assert len(rows) == basis.shape[1]
            target_cache[weight] = basis, rows

    results = {'wedge': [], 'contraction': []}
    max_group = max_output = max_conservative_bound = 0
    source_lines = 0
    for source_irrep, (module_shard, coupling_shard) in enumerate(zip(
            module['shards'], couplings['source_irrep_shards'])):
        assert source_irrep == module_shard['radical_irrep_index'] == (
            coupling_shard['source_irrep_index'])
        module_data = json.loads(gzip.decompress(
            (ROOT / module_shard['payload_path']).read_bytes()))
        paths = [tuple(record['path']) for record in
                 module_data['accepted_lowering_vectors']]
        coupling_data = json.loads(gzip.decompress(
            (ROOT / coupling_shard['payload_path']).read_bytes()))
        channels = coupling_data['channels']
        needed = {i for channel in channels for i, _, _, _ in
                  channel['couplings']}
        weight_key = ','.join(map(str, module_shard['highest_weight']))
        if weight_key not in factor:
            continue
        highest_lines = factor[weight_key]['basis']
        for highest in highest_lines:
            seed = collections.defaultdict(int)
            for kind, axes, physical_kind, physical_axes, value in highest:
                seed[(kind, tuple(axes), physical_kind,
                      tuple(physical_axes))] += value
            cache = {(): {key: value for key, value in seed.items() if value}}

            def lowered(path):
                if path not in cache:
                    cache[path] = lowering.lower_source_all(
                        lowered(path[:-1]), path[-1])
                return cache[path]

            factor_vectors = {i: lowered(paths[i]) for i in needed}
            for mode in ('wedge', 'contraction'):
                matching = [x for x in channels if x['mode'] == mode]
                output_channels = []
                for channel in matching:
                    weight = tuple(channel['target_weight_doubled'])
                    basis, rows = target_cache[weight]
                    if not channel['couplings']:
                        output_channels.append({'numerator': [0]*(0 if basis is None else basis.shape[1]),
                                                'denominator': 1,
                                                'highest_contracted_tensor_nonzero_cells': 0})
                        continue
                    denominator = lcm(*(entry[3]
                                        for entry in channel['couplings']))
                    abstract = collections.defaultdict(int)
                    for i, beta, numerator, den in channel['couplings']:
                        coefficient = numerator * (denominator // den)
                        for source_key, value in factor_vectors[i].items():
                            abstract[(*source_key, beta)] += coefficient * value
                    abstract = {key: value for key, value in abstract.items() if value}
                    groups = collections.defaultdict(
                        lambda: np.zeros(128, dtype=np.complex128))
                    for (kind, axes, physical_kind, physical_axes, beta), value in abstract.items():
                        if (kind, axes) not in exterior_cache:
                            exterior_cache[(kind, axes)] = (
                                source_frame.exterior_numerators(kind, axes))
                        for external, external_value in exterior_cache[(kind, axes)].items():
                            destination = groups[(kind, external, beta)]
                            for j, physical_value in even_options(
                                    physical_kind, physical_axes):
                                destination[j] += (value * external_value *
                                                   physical_value)
                    tensor = np.zeros((11, 32, 128), dtype=np.complex128)
                    for (kind, axes, beta), vector in groups.items():
                        if not np.any(vector):
                            continue
                        for axis, matrix in enumerate(projected(kind, axes)):
                            if np.any(matrix[:, beta]):
                                tensor[axis] += np.outer(matrix[:, beta], vector)
                    flat = tensor.reshape(-1)
                    if basis is None:
                        assert not np.any(flat), weight
                        output_channels.append({'numerator': [],
                                                'denominator': denominator,
                                                'highest_contracted_tensor_nonzero_cells': 0})
                        continue
                    local_group = max((int(np.max(np.abs(v))) for v in groups.values()),
                                      default=0)
                    max_group = max(max_group, local_group)
                    max_output = max(max_output, int(np.max(np.abs(flat))))
                    local_operator = max((int(np.max(np.abs(m)))
                                          for matrices in projected_cache.values()
                                          for m in matrices), default=0)
                    conservative = (local_group * max(1, len(groups)) *
                                    local_operator)
                    max_conservative_bound = max(max_conservative_bound, conservative)
                    assert conservative < 2 ** 53
                    numeric = np.linalg.solve(basis[rows], flat[rows])
                    real = [Fraction(float(z.real)).limit_denominator(1 << 24)
                            for z in numeric]
                    imag = [Fraction(float(z.imag)).limit_denominator(1 << 24)
                            for z in numeric]
                    coordinate_denominator = lcm(*(z.denominator for z in real+imag))
                    nums = np.array([complex(int(a*coordinate_denominator),
                                             int(b*coordinate_denominator))
                                     for a, b in zip(real, imag)])
                    assert np.array_equal(basis @ nums,
                                          coordinate_denominator * flat)
                    assert all(z.imag == 0 for z in nums)
                    output_channels.append({
                        'numerator': [int(z.real) for z in nums],
                        'denominator': coordinate_denominator * denominator,
                        'highest_contracted_tensor_nonzero_cells':
                            int(np.count_nonzero(flat))})
                results[mode].append(output_channels)
            source_lines += 1
            print(f'source line {source_lines}/{source_count} complete', flush=True)
    assert source_lines == source_count
    assert len(results['wedge']) == len(results['contraction']) == source_count
    assert [sum(len(channel['numerator']) for channel in columns)
            for columns in results['wedge']] == [wedge_rows]*source_count
    assert [sum(len(channel['numerator']) for channel in columns)
            for columns in results['contraction']] == [contraction_rows]*source_count
    report = {
        'schema': f'coupled-vector-320-factorized-scalar-k{DEGREE}-bands-v1',
        'passed': True,
        'source_degree': DEGREE,
        'wedge_shape': [wedge_rows, source_count],
        'contraction_shape': [contraction_rows, source_count],
        'unit_highest_normalization': True,
        'wedge_columns_by_target_type': results['wedge'],
        'contraction_columns_by_target_type': results['contraction'],
        'all_full_tensor_target_basis_residuals_zero': True,
        'max_abs_physical_group_cell': max_group,
        'max_abs_output_cell': max_output,
        'conservative_integer_double_bound': max_conservative_bound,
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (RADICAL, COUPLINGS, FACTOR, TARGET, INDEX,
                          *(ROOT / x['payload_path'] for x in module['shards']),
                          *(ROOT / x['payload_path'] for x in
                            couplings['source_irrep_shards']),
                          physical.JOIN, Path(lowering.__file__),
                          Path(source_frame.__file__), Path(operator.__file__),
                          Path(lowering.__file__), Path(even_frame.__file__),
                          even_frame.FRAME,
                          Path(__file__))},
        'boundary': f'Complete scalar wedge k{DEGREE}-to-k{DEGREE+1} and first-s contraction k{DEGREE}-to-k{DEGREE-1} blocks where defined, in the unit-highest coevaluation basis, constructed by factorized Gram contraction without full invariant scalar tensors. This is not the full 393-column matrix, Fhat row, odd16 block, or physical head.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT),
                      'wedge_shape': [wedge_rows, source_count],
                      'contraction_shape': [contraction_rows, source_count],
                      'max_bound': max_conservative_bound}))


if __name__ == '__main__':
    main()
