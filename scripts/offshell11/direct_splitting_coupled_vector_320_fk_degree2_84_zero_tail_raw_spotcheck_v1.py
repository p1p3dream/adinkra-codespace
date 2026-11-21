#!/usr/bin/env python3
"""Independent raw radical-quintuple spot checks of the finite null tail."""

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
FRAME = BASE / 'coupled_vector_320_transverse_form_frame_join_v1.json'
TAIL = BASE / 'coupled_vector_320_fk_degree2_84_survivor_zero_tail_v1.json'
OUT = BASE / 'coupled_vector_320_fk_degree2_84_zero_tail_raw_spotcheck_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert json.loads(TAIL.read_text())['passed']
    payload = json.loads(gzip.decompress(PAYLOAD.read_bytes()))
    # Deterministic, dispersed ordinary radical coordinates, not highest contractions.
    all_quintuples = list(itertools.combinations(range(16), 5))
    positions = [0, 37, 109, 257, 509, 1009, 2011, 3001, 4001, 4367]
    quintuples = [all_quintuples[i] for i in positions]
    relevant = set(itertools.chain.from_iterable(
        itertools.combinations(q, 4) for q in quintuples))
    phase, _ = spinor.phase_adapter(spinor.read_gamma())
    frame = json.loads(FRAME.read_text())
    n = np.array([[complex(*z) for z in row]
                  for row in frame['vector_inverse_numerator']])
    wedge = bridge.wedge3(n)
    triples = {x: i for i, x in enumerate(itertools.combinations(range(9), 3))}
    _, c, gamma, metric, dual = operator.frame()
    projected = {}
    exterior = {}

    def evaluate(multipliers):
        terms = collections.defaultdict(int)
        for multiplier, block in zip(multipliers, payload['blocks']):
            for kind, axes, physical_kind, physical_axes, radical_axes, value in block['primitive_coefficients']:
                radical_axes = tuple(radical_axes)
                if radical_axes in relevant:
                    terms[(kind, tuple(axes), physical_kind,
                           tuple(physical_axes), radical_axes)] += multiplier * value
        terms = {k: v for k, v in terms.items() if v}
        groups = {q: collections.defaultdict(lambda: np.zeros(128, np.complex128))
                  for q in quintuples}
        for (kind, axes, physical_kind, physical_axes, radical_axes), value in terms.items():
            assert kind == 'form' and physical_kind == '84'
            if axes not in exterior:
                exterior[axes] = source_frame.exterior_numerators(kind, axes)
            physical = [(44 + j, z) for j, z in enumerate(wedge[triples[physical_axes]]) if z]
            radical_phase = int(np.prod([phase[a] for a in radical_axes]))
            for beta in range(16):
                new = 15 - beta
                if new in radical_axes:
                    continue
                quintuple = tuple(sorted((*radical_axes, new)))
                if quintuple not in groups:
                    continue
                orientation = (-1) ** sum(new > old for old in radical_axes)
                coefficient = value * radical_phase * (-phase[beta]) * orientation
                for external_axes, external_value in exterior[axes].items():
                    vector = groups[quintuple][(external_axes, beta)]
                    for physical_index, physical_value in physical:
                        vector[physical_index] += coefficient * external_value * physical_value
        counts = []
        for q, group in groups.items():
            tensor = np.zeros((11, 32, 128), np.complex128)
            for (axes, beta), vector in group.items():
                if axes not in projected:
                    _, raw = operator.jet.matrices(gamma, c, metric, axes)
                    projected[axes], _ = operator.jet.project(raw, dual, metric)
                for axis, matrix in enumerate(projected[axes]):
                    if np.any(matrix[:, beta]):
                        tensor[axis] += np.outer(matrix[:, beta], vector)
            counts.append(int(np.count_nonzero(tensor)))
        return len(terms), counts

    good_terms, good = evaluate([77, -165, 231, 55])
    mutant_terms, bad = evaluate([78, -165, 231, 55])
    assert good == [0] * len(quintuples), good
    assert sum(bad) > 0
    report = {
        'schema': 'coupled-vector-320-fk-degree2-84-zero-tail-raw-spotcheck-v1',
        'passed': True,
        'ordinary_radical_quintuples': [list(x) for x in quintuples],
        'complete_11x32x128_nonzero_cells': good,
        'single_coefficient_mutation_nonzero_cells': bad,
        'abstract_source_terms': good_terms,
        'mutant_abstract_source_terms': mutant_terms,
        'raw_full_radical_tensor_replay': False,
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (PAYLOAD, FRAME, TAIL, Path(__file__))},
        'boundary': 'Ten deterministic ordinary radical quintuples, not the entire 4368-coordinate radical degree-five tensor. This independent raw check supplements, but does not replace, the complete highest-weight and equivariance proof.'
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'ordinary_zero_components': len(quintuples),
                      'mutant_nonzero_components': sum(x > 0 for x in bad)}))


if __name__ == '__main__':
    main()
