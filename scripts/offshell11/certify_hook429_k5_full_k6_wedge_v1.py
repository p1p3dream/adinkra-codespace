#!/usr/bin/env python3
"""Full degree-six wedge from all forty hook degree-five scalar lines."""

import collections
import gzip
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator
import direct_splitting_coupled_vector_320_source_scalar_n1_v1 as lower
import direct_splitting_coupled_vector_320_source_spinor_factor_physical_v1 as source_frame
import p06_grade24_h3_type768_highest_gate as spinor
from certify_hook429_k1_active_factor_v1 import physical_source_map, selected_rows

ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
SOURCE = BASE / 'hook429_k5_odd_highest_v1.json'
MODULE = OLD / 'coupled_vector_320_radical_module_k5_v1.json'
COUPLINGS = OLD / 'coupled_vector_320_factorized_radical_k5_bands_v1.json'
TARGET = OLD / 'coupled_vector_320_full_even_factor_physical_v1.json'
GATE = BASE / 'hook429_k6_active_cokernel_v1.json'
CORRECTION = BASE / 'hook429_k3_k5_second_symbol_lift_v1.json'
OLD_WEDGE = OLD / 'coupled_vector_320_factorized_scalar_k5_bands_v1.json'
OUT = BASE / 'hook429_k5_full_k6_wedge_v1.json'
WEIGHTS = ((2, 2, 0, 0), (2, 2, 2, 0), (4, 2, 0, 0),
           (4, 2, 2, 0), (4, 2, 2, 2), (4, 4, 2, 2),
           (6, 2, 0, 0), (6, 2, 2, 0))
ROWS = (12, 36)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def lower_hook(vector, root):
    out = collections.defaultdict(int)
    for (h, b, d, v, a), value in vector.items():
        for (new_h,), factor in lower.move_axes('vector', (h,), root):
            out[new_h, b, d, v, a] += value * factor
        for (new_b, new_d), factor in lower.move_axes('form', (b, d), root):
            out[h, new_b, new_d, v, a] += value * factor
        moved = lower.vector_lower(v, root)
        if moved:
            out[h, b, d, moved[0], a] += value * moved[1]
        moved_a = lower.spinor_lower(a, root)
        if moved_a is not None:
            out[h, b, d, v, moved_a] += value
    return {key: value for key, value in out.items() if value}


def main():
    paths = (SOURCE, MODULE, COUPLINGS, TARGET, GATE, CORRECTION, OLD_WEDGE)
    source, module, couplings, target, gate, correction, old_wedge = [
        json.loads(p.read_text()) for p in paths]
    assert all(x['passed'] for x in (source, module, couplings, target,
                                    gate, correction, old_wedge))
    assert gate['necessary_degree6_wedge_rows'] == list(ROWS)
    target_by_weight = {tuple(b['weight_doubled']): b for b in target['target']}
    target_data = {}
    for weight in WEIGHTS:
        block = target_by_weight[weight]
        basis = np.zeros((11 * 32 * 128, len(block['lines'])), dtype=np.complex128)
        for col, line in enumerate(block['lines']):
            for axis, alpha, physical, real, imag in line['records']:
                basis[(axis * 32 + alpha) * 128 + physical, col] += complex(real, imag)
        rows = selected_rows(basis, 65537)
        assert len(rows) == len(block['lines'])
        target_data[weight] = (basis, rows)
    mapping, reconstruct = physical_source_map()
    _, charge, gamma, metric, dual = operator.frame()
    projected_cache = {}
    exterior_cache = {}

    def projected(external):
        if external not in projected_cache:
            h, b, d = external
            raw = [np.zeros((32, 32), np.complex128) for _ in range(11)]
            raw[h] = charge @ gamma[b] @ gamma[d]
            projected_cache[external], _ = operator.jet.project(raw, dual, metric)
        return projected_cache[external]

    def exterior(h, b, d):
        key = h, b, d
        if key not in exterior_cache:
            exterior_cache[key] = [(orth_h, orth_b, orth_d, h_value * form_value)
                for orth_h, h_value in source_frame.choices(h)
                for (orth_b, orth_d), form_value in
                source_frame.exterior_numerators('form', (b, d)).items()]
        return exterior_cache[key]

    hook_columns = list(range(40))
    needed_cols = set(hook_columns)
    assert len(needed_cols) == 40
    source_offsets = [0]
    for block in source['blocks']:
        source_offsets.append(source_offsets[-1] + len(block['basis']))
    assert source_offsets == [0, 14, 24, 34, 40]
    results = {}
    maximum = 0
    for source_irrep, block in enumerate(source['blocks']):
        local_cols = [col for col in hook_columns
                      if source_offsets[source_irrep] <= col < source_offsets[source_irrep + 1]]
        if not local_cols:
            continue
        module_shard = module['shards'][[0, 1, 3, 4][source_irrep]]
        coupling_shard = couplings['source_irrep_shards'][[0, 1, 3, 4][source_irrep]]
        assert module_shard['highest_weight'] == block['weight_doubled']
        module_data = json.loads(gzip.decompress(
            (ROOT / module_shard['payload_path']).read_bytes()))
        coupling_data = json.loads(gzip.decompress(
            (ROOT / coupling_shard['payload_path']).read_bytes()))
        paths_by_index = [tuple(record['path']) for record in
                          module_data['accepted_lowering_vectors']]
        channels = {tuple(x['target_weight_doubled']): x for x in
                    coupling_data['channels'] if x['mode'] == 'wedge' and
                    tuple(x['target_weight_doubled']) in WEIGHTS}
        for column in local_cols:
            line = block['basis'][column - source_offsets[source_irrep]]
            seed = collections.defaultdict(int)
            for (h, b, d, v, a), value in line:
                seed[h, b, d, v, a] += value
            cache = {(): dict(seed)}

            def lowered(path):
                if path not in cache:
                    cache[path] = lower_hook(lowered(path[:-1]), path[-1])
                return cache[path]

            entry = {}
            for weight in WEIGHTS:
                channel = channels[weight]
                basis, selected = target_data[weight]
                if not channel['couplings']:
                    entry[str(weight)] = {'numerator': [0] * basis.shape[1],
                                          'denominator': 1}
                    continue
                denominator = math.lcm(*(x[3] for x in channel['couplings']))
                abstract = collections.defaultdict(int)
                for index, beta, numerator, den in channel['couplings']:
                    factor = numerator * (denominator // den)
                    for key, value in lowered(paths_by_index[index]).items():
                        abstract[(*key, beta)] += factor * value
                groups = collections.defaultdict(lambda: np.zeros(144, dtype=np.complex128))
                for (h, b, d, v, a, beta), value in abstract.items():
                    if not value:
                        continue
                    for orth_h, orth_b, orth_d, ext_value in exterior(h, b, d):
                        groups[(orth_h, orth_b, orth_d), beta] += (
                            value * ext_value * mapping[v, a])
                output = np.zeros((11, 32, 128), dtype=np.complex128)
                for (external, beta), full in groups.items():
                    if not np.any(full):
                        continue
                    free = full[:128]
                    assert np.array_equal(reconstruct @ free, full)
                    for axis, matrix in enumerate(projected(external)):
                        if np.any(matrix[:, beta]):
                            output[axis] += np.outer(matrix[:, beta], free)
                flat = output.reshape(-1)
                maximum = max(maximum, int(max(np.max(np.abs(flat.real)),
                                                np.max(np.abs(flat.imag)))))
                numeric = np.linalg.solve(basis[selected], flat[selected])
                rational = [(Fraction(float(z.real)).limit_denominator(1 << 24),
                             Fraction(float(z.imag)).limit_denominator(1 << 24))
                            for z in numeric]
                den = math.lcm(*(z.denominator for pair in rational for z in pair))
                nums = np.array([complex(int(real * den), int(imag * den))
                                 for real, imag in rational])
                assert not np.any(nums.imag)
                bound = max(den * maximum, 8 * np.max(np.abs(basis)) *
                            np.max(np.abs(nums)))
                assert bound < 2**53
                assert np.array_equal(basis @ nums, den * flat)
                entry[str(weight)] = {'numerator': [int(z.real) for z in nums],
                                      'denominator': den}
            results[column] = entry
            print('hook k5 column', column, 'targeted k6 rows complete', flush=True)
    assert set(results) == needed_cols
    assert len(results) == 40
    offsets = [0]
    for weight in WEIGHTS:
        offsets.append(offsets[-1] + len(target_data[weight][0][0]))
    assert offsets == [0, 8, 16, 24, 32, 40, 42, 44, 46]
    for col in range(40):
        assert len(results[col]) == 8
    selected_check = json.loads((BASE / 'hook429_k5_targeted_k6_wedge_v1.json').read_text())
    assert selected_check['passed']
    for col in range(40):
        for weight, row in ((WEIGHTS[1], 4), (WEIGHTS[4], 4)):
            full = results[col][str(weight)]
            assert Fraction(full['numerator'][row], full['denominator']) == \
                Fraction(*selected_check['hook_wedge_rows'][str(col)][str(weight)])
    report = {
        'schema': 'hook429_k5_full_k6_wedge_v1', 'passed': True,
        'shape': [46, 40], 'target_weights': [list(x) for x in WEIGHTS],
        'target_offsets': offsets, 'columns': {str(k): v for k, v in results.items()},
        'targeted_cokernel_rows_replayed': True,
        'max_abs_output_cell': maximum,
        'boundary': 'Full physical-tensor wedge of all forty hook degree-five scalar lines into all 46 degree-six target rows. This does not by itself solve the degree-six active equation or the regular s-dependent bands.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
            (*paths, BASE / 'hook429_k5_targeted_k6_wedge_v1.json',
             *(ROOT / x['payload_path'] for x in module['shards']),
             *(ROOT / x['payload_path'] for x in couplings['source_irrep_shards']),
             Path(operator.__file__), Path(source_frame.__file__),
             Path(spinor.__file__), Path(lower.__file__), Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'sha256': sha(OUT), 'shape': report['shape']}))


if __name__ == '__main__':
    main()
