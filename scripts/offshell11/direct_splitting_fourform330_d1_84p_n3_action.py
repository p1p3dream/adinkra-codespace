#!/usr/bin/env python3
"""Physical null-frame action of the four abstract 84p/N3 source intertwiners."""
import gzip
import hashlib
import itertools
import json
import struct
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_high_probe as high
import direct_splitting_fourform330_d1_fivecol as five
import p06_grade24_h3_type768_physical_source as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
from p06_selector_n1_128_right128_total768_highest import exact_kernel

PAYLOAD = ROOT / 'results/direct_splitting_fourform330_d1_20261031/84p_n3_intertwiners.json.gz'
OUT = ROOT / 'results/direct_splitting_fourform330_d1_20261031/84p_n3_action.json'
PHASE = ROOT / 'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
TRIPLES = list(itertools.combinations(range(9), 3))
TRIPLE_INDEX = {x: i for i, x in enumerate(TRIPLES)}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def gaussian(value):
    a, b = int(round(value.real)), int(round(value.imag))
    if complex(a, b) != value:
        raise AssertionError('non-Gaussian coordinate')
    return a, b


def abstract_metric_dual(ext):
    paired = tuple(sorted(8 - x for x in ext))
    gram = -1
    for x in ext:
        gram *= 4 if x == 4 else 2
    if 16 % gram:
        raise AssertionError('nonintegral 16-scaled metric inverse')
    return paired, 16 // gram


def external_physical(ext):
    out = defaultdict(complex)
    for choices in itertools.product(*(adapter.vector_numerators(v) for v in ext)):
        axes = tuple(v for v, _ in choices)
        orientation = five.sign(axes)
        if orientation:
            value = orientation
            for _, coefficient in choices:
                value *= coefficient
            out[TRIPLE_INDEX[tuple(sorted(axes))]] += value
    return [(key, value) for key, value in out.items() if value]


def source_join(intertwiners, phases, spinor_inverse, t):
    external = [external_physical(ext) for ext in TRIPLES]
    vectors = [adapter.vector_numerators(v) for v in range(9)]
    spinors = [[(beta, phases[a] * spinor_inverse[16 + beta, a])
                for beta in range(16) if spinor_inverse[16 + beta, a]]
               for a in range(16)]
    radial = {}
    for triple in itertools.combinations(range(16), 3):
        mapped = [t[a] for a in triple]
        labels = tuple(x for x, _ in mapped)
        orientation = five.sign(labels)
        radial[triple] = (tuple(sorted(labels)),
                          orientation * phases[triple[0]] * phases[triple[1]] * phases[triple[2]]
                          * mapped[0][1] * mapped[1][1] * mapped[2][1])
    result = [defaultdict(complex) for _ in range(4)]
    for ext_index, ext in enumerate(TRIPLES):
        dual, factor = abstract_metric_dual(ext)
        source_index = TRIPLE_INDEX[dual]
        for channel in range(4):
            for v, a, r, numerator, denominator in intertwiners[source_index][channel]:
                coefficient = factor * numerator / denominator
                rkey, radial_sign = radial[tuple(r)]
                for external_index, external_value in external[ext_index]:
                    for physical_vector, vector_value in vectors[v]:
                        if physical_vector >= 8:
                            continue
                        for beta, spinor_value in spinors[a]:
                            key = external_index, 128 + 16 * physical_vector + beta, rkey
                            result[channel][key] += (coefficient * radial_sign * external_value
                                                     * vector_value * spinor_value)
    return [{key: value for key, value in column.items() if value} for column in result]


def action(source, operators, inverse):
    out = defaultdict(complex)
    active_cache = {}
    for (external, physical, radical), coefficient in source.items():
        for (a, b), (operator, _) in operators[TRIPLES[external]].items():
            for target, derivative, orientation in ((a, b, 1), (b, a, -1)):
                cache_key = physical, derivative
                if cache_key not in active_cache:
                    steps = []
                    for state, value in inverse[physical].items():
                        step, new = cd.active_word(1 << derivative, state)
                        if step:
                            steps.append((new, step * complex(*value)))
                    active_cache[cache_key] = steps
                for state, value in active_cache[cache_key]:
                    # Three radical generators are odd, hence the graded
                    # crossing sign for D_active is negative.
                    out[(target, state, radical)] -= orientation * coefficient * complex(*operator) * value
    return {key: gaussian(value) for key, value in out.items() if value}


def rank_mod(columns, prime):
    pivots = {}
    for column in columns:
        row = {key: (value[0] % prime, value[1] % prime)
               for key, value in column.items() if value != (0, 0)}
        # Take real and imaginary coordinates over F_p.
        vector = {(key, component): value for key, pair in row.items()
                  for component, value in enumerate(pair) if value}
        while vector:
            lead = min(vector)
            old = pivots.get(lead)
            if old is None:
                scale = pow(vector[lead], -1, prime)
                pivots[lead] = {key: value * scale % prime for key, value in vector.items()}
                break
            scale = vector[lead]
            vector = {key: (vector.get(key, 0) - scale * old.get(key, 0)) % prime
                      for key in set(vector) | set(old)}
            vector = {key: value for key, value in vector.items() if value}
    return len(pivots)


def main():
    with gzip.open(PAYLOAD, 'rt') as handle:
        payload = json.load(handle)
    if len(payload['intertwiners']) != 84:
        raise AssertionError('84 intertwiner columns')
    phases = json.loads(PHASE.read_text())['abstract_spinor_phase_from_physical']
    t = cd.charge_dual()
    rflat = np.array(struct.unpack_from('<2048q', adapter.JOIN.read_bytes(), 8 + 168),
                     dtype=np.int64).reshape(32, 32, 2)
    spinor_inverse = rflat[:, :, 0] + 1j * rflat[:, :, 1]
    source = source_join(payload['intertwiners'], phases, spinor_inverse, t)
    operators, _, _ = high.operators(t)
    _, inverse = cd.read_join()
    residual = [action(column, operators, inverse) for column in source]
    rows = defaultdict(dict)
    for column, values in enumerate(residual):
        for key, (real, imaginary) in values.items():
            if real:
                rows[(key, 0)][column] = real
            if imaginary:
                rows[(key, 1)][column] = imaginary
    exact_rank, kernel = exact_kernel(rows, 4)
    if exact_rank != 3 or len(kernel) != 1:
        raise AssertionError(f'four-channel exact residual rank {exact_rank,len(kernel)}')
    relation = kernel[0]
    for row in rows.values():
        if sum(row.get(j, 0) * relation[j] for j in range(4)):
            raise AssertionError('exact residual kernel relation')
    report = {
        'schema': 'direct-splitting-fourform330-d1-84p-n3-action-v1',
        'passed': True,
        'source_support': [len(column) for column in source],
        'constraint_residual_support': [len(column) for column in residual],
        'constraint_residual_rank_mod': {str(p): rank_mod(residual, p) for p in (65521, 65537)},
        'constraint_residual_exact_rank': exact_rank,
        'constraint_residual_primitive_kernel': relation,
        'constraint_residual_exact_coordinate_rows': len(rows),
        'normalization': '16 times inverse abstract exterior3 metric, exact physical vector/spinor join, charge-dual D labels, odd-N3 active-D crossing sign',
        'bindings': {str(path.relative_to(ROOT)): sha(path)
                     for path in (PAYLOAD, PHASE, adapter.PHYS, adapter.JOIN,
                                  cd.GAMMA, cd.SCREEN, cd.JOIN)},
        'boundary': 'Exact physical/Morita null leading residual of four 84p/N3 abstract scalar intertwiners. Independent source normalization, C_sigma membership, scalar Fhat overlap and intrinsic lattice are separate. No no-head claim.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'source_support': report['source_support'],
                      'residual_support': report['constraint_residual_support'],
                      'rank': report['constraint_residual_rank_mod']}))


if __name__ == '__main__':
    main()
