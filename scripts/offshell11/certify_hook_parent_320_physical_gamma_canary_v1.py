#!/usr/bin/env python3
"""Pin both hook-to-320 gamma contractions in the archived physical frame."""

import hashlib
import json
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as frame


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
CHANNELS = BASE / 'channels_v1.json'
OUT = BASE / 'physical_gamma_canary_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert json.loads(CHANNELS.read_text())['passed']
    _, charge, gamma, metric, dual = frame.frame()
    rows = []
    for form_degree, slots in ((2, (2, 3, 4)), (5, (2, 3, 4, 5, 6, 7))):
        raw = [np.zeros((32, 32), dtype=np.complex128) for _ in range(11)]
        for vector_index in slots[:2]:
            word = charge.copy()
            for form_index in slots:
                if form_index != vector_index:
                    word = word @ gamma[form_index]
            raw[vector_index] = word
        projected, trace = frame.jet.project(raw, dual, metric)
        assert np.count_nonzero(trace) == 0
        assert np.count_nonzero(raw[slots[0]]) == 32
        assert np.count_nonzero(raw[slots[1]]) == 32
        assert all(np.array_equal(projected[a], 11 * raw[a]) for a in range(11))
        mutant = [matrix.copy() for matrix in raw]
        mutant[slots[1]] *= -1
        _, mutant_trace = frame.jet.project(mutant, dual, metric)
        assert np.count_nonzero(mutant_trace) > 0
        rows.append({'hook_form_degree': form_degree,
                     'spatial_hook_vector_slots': list(slots[:2]),
                     'spatial_hook_form_slots': [[j for j in slots if j != a] for a in slots[:2]],
                     'nonzero_operator_cells': sum(int(np.count_nonzero(x)) for x in raw),
                     'gamma_trace_nonzero_cells': int(np.count_nonzero(trace)),
                     'wrong_sign_mutation_trace_nonzero_cells': int(np.count_nonzero(mutant_trace))})
    report = {'schema': 'hook-parent-320-physical-gamma-canary-v1',
              'passed': True, 'rows': rows,
              'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                               (CHANNELS, Path(frame.__file__), Path(frame.jet.__file__), Path(__file__))},
              'boundary': 'Exact nonzero and gamma-trace-zero canaries in the pinned physical gamma frame. This is not the source-superfield derivative or normalized scalar matrix.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT), 'rows': rows}))


if __name__ == '__main__':
    main()
