#!/usr/bin/env python3
"""Target only the full degree-seven wedge from all 48 hook degree-six scalar lines."""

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
import direct_splitting_coupled_vector_320_full_scalar_source_k4_v1 as even_lower
from certify_hook429_k2_active_factor_v1 import physical_even_options
import p06_grade24_h3_type768_highest_gate as spinor
from certify_hook429_k1_active_factor_v1 import selected_rows

ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
SOURCE = BASE / 'hook429_k6_even_highest_v1.json'
MODULE = OLD / 'coupled_vector_320_radical_module_k6_v1.json'
COUPLINGS = OLD / 'coupled_vector_320_factorized_radical_k6_bands_v1.json'
TARGET = OLD / 'coupled_vector_320_full_odd_factor_physical_v1.json'
GATE = BASE / 'hook429_k7_active_cokernel_v1.json'
CORRECTION = BASE / 'hook429_k3_k6_full_symbol_lift_v1.json'
OLD_WEDGE = OLD / 'coupled_vector_320_factorized_scalar_k6_bands_v1.json'
OUT = BASE / 'hook429_k6_full_k7_wedge_v1.json'
WEIGHTS = ((1, 1, 1, 1), (3, 1, 1, 1), (3, 3, 1, 1),
           (3, 3, 3, 1), (5, 1, 1, 1), (5, 3, 1, 1),
           (5, 3, 3, 1), (7, 1, 1, 1))
DUALS = (((6, 21), (7, 11)), ((2, 1),))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def lower_hook(vector, root):
    out = collections.defaultdict(int)
    low = even_lower.builder.lower
    for (h, b, d, kind, axes), value in vector.items():
        for (new_h,), factor in low.move_axes('vector', (h,), root):
            out[new_h, b, d, kind, axes] += value * factor
        for (new_b, new_d), factor in low.move_axes('form', (b, d), root):
            out[h, new_b, new_d, kind, axes] += value * factor
        if kind == '84':
            moved = even_lower.builder.exterior_lower(axes, root)
        else:
            assert kind == '44'
            moved = []
            for pos, old in enumerate(axes):
                step = low.vector_lower(old, root)
                if step is not None:
                    nxt = list(axes)
                    nxt[pos] = step[0]
                    moved.append((tuple(sorted(nxt)), step[1]))
        for nxt, factor in moved:
            out[h, b, d, kind, nxt] += value * factor
    return {key: value for key, value in out.items() if value}


def main():
    paths = (SOURCE, MODULE, COUPLINGS, TARGET, GATE, CORRECTION, OLD_WEDGE)
    source, module, couplings, target, gate, correction, old_wedge = [
        json.loads(p.read_text()) for p in paths]
    assert all(x['passed'] for x in (source, module, couplings, target,
                                    gate, correction, old_wedge))
    assert gate['necessary_degree7_wedge_duals'] == [
        [[14, 21, 0], [15, 11, 0]], [[34, 1, 0]]]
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
    frame = json.loads((OLD / 'coupled_vector_320_transverse_form_frame_join_v1.json').read_text())
    even_options = physical_even_options(frame)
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

    hook_columns = list(range(48))
    needed_cols = set(hook_columns)
    assert len(needed_cols) == 48
    source_offsets = [0]
    for block in source['blocks']:
        source_offsets.append(source_offsets[-1] + len(block['basis']))
    assert source_offsets == [0, 9, 16, 26, 34, 39, 40, 45, 48]
    results = {}
    maximum = 0
    for source_irrep, block in enumerate(source['blocks']):
        local_cols = [col for col in hook_columns
                      if source_offsets[source_irrep] <= col < source_offsets[source_irrep + 1]]
        if not local_cols:
            continue
        module_shard = module['shards'][source_irrep]
        coupling_shard = couplings['source_irrep_shards'][source_irrep]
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
            for (h, b, d), kind, axes, value in line:
                seed[h, b, d, kind, tuple(axes)] += value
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
                groups = collections.defaultdict(lambda: np.zeros(128, dtype=np.complex128))
                for (h, b, d, kind, axes, beta), value in abstract.items():
                    if not value:
                        continue
                    for orth_h, orth_b, orth_d, ext_value in exterior(h, b, d):
                        group = groups[(orth_h, orth_b, orth_d), beta]
                        for j, physical_value in even_options(kind, axes):
                            group[j] += value * ext_value * physical_value
                output = np.zeros((11, 32, 128), dtype=np.complex128)
                for (external, beta), vector in groups.items():
                    if not np.any(vector):
                        continue
                    for axis, matrix in enumerate(projected(external)):
                        if np.any(matrix[:, beta]):
                            output[axis] += np.outer(matrix[:, beta], vector)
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
            print('hook k6 column', column, 'targeted k7 duals complete', flush=True)
    assert set(results) == needed_cols
    offsets = [0]
    for weight in WEIGHTS:
        offsets.append(offsets[-1] + target_data[weight][0].shape[1])
    assert offsets == [0, 8, 22, 32, 38, 46, 50, 52, 54]
    targeted = json.loads((BASE / 'hook429_k6_targeted_k7_wedge_v1.json').read_text())
    assert targeted['passed']
    for col in targeted['hook_columns_checked']:
        for weight, dual in zip((WEIGHTS[1], WEIGHTS[3]), DUALS):
            full = results[col][str(weight)]
            assert Fraction(sum(full['numerator'][r] * c for r, c in dual),
                            full['denominator']) == Fraction(*targeted[
                                'hook_wedge_rows'][str(col)][str(weight)])
    report = {
        'schema': 'hook429_k6_full_k7_wedge_v1', 'passed': True,
        'shape': [54, 48], 'target_weights': [list(x) for x in WEIGHTS],
        'target_offsets': offsets, 'columns': {str(k): v for k, v in results.items()},
        'targeted_cokernel_duals_replayed': True,
        'max_abs_output_cell': maximum,
        'boundary': 'Full physical-tensor wedge of all 48 hook degree-six scalar lines into all 54 degree-seven target rows. This does not by itself solve the degree-seven active equation or the regular s-dependent bands.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
            (*paths, BASE / 'hook429_k6_targeted_k7_wedge_v1.json',
             *(ROOT / x['payload_path'] for x in module['shards']),
             *(ROOT / x['payload_path'] for x in couplings['source_irrep_shards']),
             Path(operator.__file__), Path(source_frame.__file__),
             Path(spinor.__file__), Path(lower.__file__),
             Path(even_lower.__file__), Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'sha256': sha(OUT), 'shape': report['shape']}))


if __name__ == '__main__':
    main()
