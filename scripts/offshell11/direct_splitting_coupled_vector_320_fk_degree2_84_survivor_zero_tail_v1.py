#!/usr/bin/env python3
"""Exact radical-degree-five zero tail of the finite special-fibre scalar source."""

import collections
import gzip
import hashlib
import itertools
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts/offshell11'))
import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator
import direct_splitting_coupled_vector_320_source_spinor_factor_physical_v1 as source_frame
import direct_splitting_coupled_vector_320_transverse_form_frame_join_v1 as bridge
import p06_grade24_h3_type768_highest_gate as spinor

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
PAYLOAD = BASE / 'coupled_vector_320_fk_degree2_84_survivor_grade4_scalar_basis_v1.json.gz'
BASIS = BASE / 'coupled_vector_320_fk_degree2_84_survivor_grade4_scalar_basis_v1.json'
SECOND = BASE / 'coupled_vector_320_fk_degree2_84_survivor_second_lift_by_highest_v1.json'
RADICAL = BASE / 'coupled_vector_320_radical_highest_k5_v1.json'
CHARACTER = BASE / 'coupled_vector_320_morita_factorized_scalar_v1.json'
FRAME = BASE / 'coupled_vector_320_transverse_form_frame_join_v1.json'
CHARGE = BASE / 'coupled_vector_320_fk_radical_charge_split_v1.json'
OUT = BASE / 'coupled_vector_320_fk_degree2_84_survivor_zero_tail_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    basis = json.loads(BASIS.read_text())
    assert basis['passed'] and basis['payload_sha256'] == sha(PAYLOAD)
    payload = json.loads(gzip.decompress(PAYLOAD.read_bytes()))
    assert json.loads(SECOND.read_text())['passed']
    assert json.loads(CHARGE.read_text())['passed']
    radical = json.loads(RADICAL.read_text())['irreps']
    character = json.loads(CHARACTER.read_text())
    assert character['by_radical_degree'][5]['radical_irrep_count'] == 5
    assert len(radical) == 5
    phase, _ = spinor.phase_adapter(spinor.read_gamma())
    highest = [{tuple(sorted(15 - a for a in indices)): value
                for indices, value in block['basis_support']}
               for block in radical]
    relevant = set()
    for functional in highest:
        for quintuple in functional:
            relevant.update(itertools.combinations(quintuple, 4))
    frame = json.loads(FRAME.read_text())
    n = np.array([[complex(*z) for z in row]
                  for row in frame['vector_inverse_numerator']])
    wedge = bridge.wedge3(n)
    triples = list(itertools.combinations(range(9), 3))
    triple_index = {t: i for i, t in enumerate(triples)}
    _, c, gamma, metric, dual = operator.frame()
    cache = {}
    external_cache = {}

    def projected(axes):
        if axes not in cache:
            _, raw = operator.jet.matrices(gamma, c, metric, axes)
            cache[axes], _ = operator.jet.project(raw, dual, metric)
        return cache[axes]

    def evaluate(multipliers):
        abstract = collections.defaultdict(int)
        for multiplier, block in zip(multipliers, payload['blocks']):
            for kind, axes, physical_kind, physical_axes, radical_axes, value in (
                    block['primitive_coefficients']):
                radical_tuple = tuple(radical_axes)
                if radical_tuple in relevant:
                    abstract[(kind, tuple(axes), physical_kind,
                              tuple(physical_axes), radical_tuple)] += (
                        multiplier * value)
        abstract = {key: value for key, value in abstract.items() if value}
        groups = [collections.defaultdict(lambda: np.zeros(128, dtype=np.complex128))
                  for _ in radical]
        for (kind, axes, physical_kind, physical_axes, radical_axes), value in abstract.items():
            assert kind == 'form' and physical_kind == '84'
            if axes not in external_cache:
                external_cache[axes] = source_frame.exterior_numerators(kind, axes)
            physical = [(44 + j, z) for j, z in enumerate(
                wedge[triple_index[physical_axes]]) if z]
            radical_phase = int(np.prod([phase[a] for a in radical_axes]))
            for beta in range(16):
                new = 15 - beta
                if new in radical_axes:
                    continue
                quintuple = tuple(sorted((*radical_axes, new)))
                orientation = (-1) ** sum(new > old for old in radical_axes)
                for block, functional in enumerate(highest):
                    if quintuple not in functional:
                        continue
                    coefficient = (value * radical_phase * (-phase[beta])
                                   * orientation * functional[quintuple])
                    for external_axes, external_value in external_cache[axes].items():
                        vector = groups[block][(external_axes, beta)]
                        for physical_index, physical_value in physical:
                            vector[physical_index] += (coefficient * external_value
                                                       * physical_value)
        outputs = []
        for group in groups:
            tensor = np.zeros((11, 32, 128), dtype=np.complex128)
            for (axes, beta), vector in group.items():
                if not np.any(vector):
                    continue
                for axis, matrix in enumerate(projected(axes)):
                    if np.any(matrix[:, beta]):
                        tensor[axis] += np.outer(matrix[:, beta], vector)
            outputs.append(tensor)
        max_group = max((float(np.max(np.abs(vector)))
                         for group in groups for vector in group.values()), default=0)
        return len(abstract), [len(x) for x in groups], max_group, outputs

    source = evaluate([77, -165, 231, 55])
    assert source[0] == 2619
    assert [x.size for x in source[3]] == [11 * 32 * 128] * 5
    assert all(not np.any(tensor) for tensor in source[3])
    mutant = evaluate([78, -165, 231, 55])
    changed = [int(np.count_nonzero(tensor)) for tensor in mutant[3]]
    assert changed[0] > 0 and changed[1] > 0
    max_operator = max(float(np.max(np.abs(matrix)))
                       for matrices in cache.values() for matrix in matrices)
    conservative_bound = int(max(source[2], mutant[2]) *
                             max(max(source[1]), max(mutant[1])) *
                             max_operator)
    assert conservative_bound < 2 ** 53
    report = {
        'schema': 'coupled-vector-320-fk-degree2-84-survivor-zero-tail-v1',
        'passed': True,
        'grade4_scalar_source_coefficients_numerator': [77, -165, 231, 55],
        'grade4_scalar_source_coefficients_denominator': 5160960,
        'abstract_terms_relevant_to_all_five_highest_contractions': source[0],
        'source_tensor_groups_by_target_type': source[1],
        'target_highest_weights': [x['highest_weight'] for x in radical],
        'highest_projection_nonzero_tensor_cells_by_type': [0] * 5,
        'single_coefficient_mutation_changed_cells_by_type': changed,
        'conservative_complex_double_integer_exactness_bound': conservative_bound,
        'complete_radical_degree5_irrep_count': 5,
        'proof_method': 'The grade-four scalar source is invariant. Its radical derivative and projected 320 map are Spin9-equivariant. Each of the five complete radical-degree-five highest contractions is the zero full 11x32x128 physical tensor, so the entire invariant degree-five residual vanishes.',
        'raw_full_radical_tensor_replay': False,
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in
                         (PAYLOAD, BASIS, SECOND, RADICAL, CHARACTER, FRAME,
                          CHARGE, Path(source_frame.__file__),
                          Path(operator.__file__), Path(__file__))},
        'boundary': 'Exact finite-tail closure at the null special fibre for the specified degree-two 84 scalar source with degree-three and degree-four corrections. No degree-five source is needed in this fixed fibre. This does not establish a regular-DVR section, nonzero Fhat readout, physical off-shell closure, or irreducibility.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'mutation_cells': changed, 'exactness_bound': conservative_bound}))


if __name__ == '__main__':
    main()
