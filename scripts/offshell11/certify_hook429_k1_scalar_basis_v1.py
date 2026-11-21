#!/usr/bin/env python3
"""Descend nine hook429 spinor-highest lines to degree-one scalars."""

import hashlib
import json
from collections import defaultdict, deque
from pathlib import Path

import p06_grade24_h3_type768_highest_gate as spin
import direct_splitting_coupled_vector_320_morita_source_scalar_n0_v1 as source0
import direct_splitting_coupled_vector_320_source_scalar_n1_v1 as old_n1


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
HIGHEST = BASE / 'hook429_k1_spinor_highest_v1.json'
OUT = BASE / 'hook429_k1_scalar_basis_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def lower_factor(vector, root):
    out = defaultdict(int)
    for (h, b, c, v, a), value in vector.items():
        moved = old_n1.vector_lower(h, root) if h < 9 else None
        if moved:
            out[(moved[0], b, c, v, a)] += value * moved[1]
        for pair, coefficient in old_n1.move_axes('form', (b, c), root):
            out[(h, *pair, v, a)] += value * coefficient
        moved = old_n1.vector_lower(v, root)
        if moved:
            out[(h, b, c, moved[0], a)] += value * moved[1]
        moved_a = old_n1.spinor_lower(a, root)
        if moved_a is not None:
            out[(h, b, c, v, moved_a)] += value
    return {key: value for key, value in out.items() if value}


def raise_factor(vector, root):
    out = defaultdict(int)
    for (h, b, c, v, a), value in vector.items():
        for (moved,), coefficient in source0.external_roots('vector', (h,), root):
            out[(moved, b, c, v, a)] += value * coefficient
        for pair, coefficient in source0.external_roots('form', (b, c), root):
            out[(h, *pair, v, a)] += value * coefficient
        moved = spin.vector_raise(v, root)
        if moved:
            out[(h, b, c, moved[0], a)] += value * moved[1]
        moved_a = spin.spin_raise(a, root)
        if moved_a is not None:
            out[(h, b, c, v, moved_a)] += value
    return {key: value for key, value in out.items() if value}


def descend(seed):
    vectors = {0: seed}
    phases = {0: 1}
    queue = deque([0])
    alternate_routes = 0
    while queue:
        a = queue.popleft()
        for root in range(4):
            b = old_n1.spinor_lower(a, root)
            if b is None:
                continue
            moved = lower_factor(vectors[a], root)
            assert moved
            if b in vectors:
                assert vectors[b] == moved
                assert phases[b] == -phases[a]
                alternate_routes += 1
            else:
                vectors[b] = moved
                phases[b] = -phases[a]
                queue.append(b)
    assert len(vectors) == len(phases) == 16
    return vectors, phases, alternate_routes


def main():
    highest = json.loads(HIGHEST.read_text())
    assert highest['passed'] and highest['basis_dimension'] == 9
    supports = []
    route_checks = 0
    for line in highest['basis']:
        seed = {tuple(key): value for key, value in line}
        vectors, phases, checked = descend(seed)
        route_checks += checked
        scalar = defaultdict(int)
        for a, vector in vectors.items():
            radical = 15 - a
            for key, value in vector.items():
                scalar[(*key, radical)] += phases[a] * value
        scalar = {key: value for key, value in scalar.items() if value}
        assert scalar
        assert all(tuple(source0.weight((h, b, c))[i] + spin.vw(v)[i] +
                         spin.sw(a)[i] + spin.sw(r)[i] for i in range(4)) ==
                   (0, 0, 0, 0) for h, b, c, v, a, r in scalar)
        for root in range(4):
            residual = defaultdict(int)
            for (h, b, c, v, a, radical), value in scalar.items():
                for key, coefficient in raise_factor(
                        {(h, b, c, v, a): value}, root).items():
                    residual[(*key, radical)] += coefficient
                moved = spin.spin_raise(radical, root)
                if moved is not None:
                    residual[(h, b, c, v, a, moved)] += value
            assert not any(residual.values()), (root, len(scalar))
        supports.append([[list(key), value] for key, value in sorted(scalar.items())])
    assert len(supports) == 9
    report = {
        'schema': 'hook429_k1_scalar_basis_v1',
        'passed': True,
        'radical_degree': 1,
        'basis_dimension': len(supports),
        'support_sizes': [len(x) for x in supports],
        'alternate_lowering_route_checks': route_checks,
        'basis': supports,
        'boundary': 'Complete abstract degree-one scalar basis for hook429 tensor physical128 tensor radical16. Physical-frame normalization and hook-to-320 coefficient bands remain open.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (HIGHEST, Path(spin.__file__), Path(source0.__file__),
                          Path(old_n1.__file__), Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'support_sizes': report['support_sizes'],
                      'alternate_routes': route_checks}))


if __name__ == '__main__':
    main()
