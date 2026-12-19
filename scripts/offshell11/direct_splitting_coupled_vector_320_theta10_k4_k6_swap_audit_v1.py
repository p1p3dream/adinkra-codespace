#!/usr/bin/env python3
"""Exact factor-swap certificate for the vector-parent theta-ten k6 sources."""

import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta10_source_swap as swap
import p06_grade24_h3_type768_highest_gate as spin

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
CHAR = BASE / 'coupled_vector_320_theta10_character_v1.json'
OUT = BASE / 'coupled_vector_320_theta10_k4_k6_swap_audit_v1.json'
TARGETS = {'scalar': (0, 0, 0, 0), 'vector9': (2, 0, 0, 0)}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source_columns(target):
    right = defaultdict(list)
    for active in itertools.combinations(range(16), 6):
        weight = tuple(sum(spin.sw(i)[a] for i in active) for a in range(4))
        right[weight].append(active)
    for radical in itertools.combinations(range(16), 4):
        weight = tuple(sum(spin.sw(i)[a] for i in radical) for a in range(4))
        needed = tuple(target[a] - weight[a] for a in range(4))
        for active in right.get(needed, ()):
            yield radical, active


def main():
    assert not OUT.exists()
    character = json.loads(CHAR.read_text())
    assert character['passed']
    blocks = {}
    bindings = {CHAR, Path(__file__), Path(spin.__file__), Path(swap.__file__)}
    for label, target in TARGETS.items():
        path = BASE / f'coupled_vector_320_theta10_highest_k4_{label}_v1.json'
        highest = json.loads(path.read_text())
        bindings.add(path)
        expected4 = character['theta10_vector_by_radical_degree'][4][
            'scalar_copies' if label == 'scalar' else 'vector9_copies']
        expected6 = character['theta10_vector_by_radical_degree'][6][
            'scalar_copies' if label == 'scalar' else 'vector9_copies']
        assert highest['passed'] and highest['radical_degree'] == 4
        assert highest['external_type'] == label
        assert highest['multiplicity'] == expected4 == expected6
        assert highest['rank'] + expected4 == highest['weight_columns']
        assert highest['exact_raising_residual']['kernel_vectors'] == expected4
        columns = edges = 0
        for radical, active in source_columns(target):
            original = swap.edges(radical, active)
            swapped = swap.edges(active, radical)
            expected = [((root, act, rad), coefficient)
                        for (root, rad, act), coefficient in original]
            assert sorted(expected) == sorted(swapped)
            columns += 1
            edges += len(original)
        assert columns == highest['weight_columns']
        assert len(highest['basis']) == expected4
        assert all(len(seed) == size for seed, size in zip(
            highest['basis'], highest['basis_supports']))
        blocks[label] = {
            'weight_columns_checked': columns,
            'signed_raising_edges_checked': edges,
            'k4_rank': highest['rank'],
            'k4_kernel_and_k6_character_multiplicity': expected4,
            'basis_supports': highest['basis_supports'],
            'swapped_basis_complete': True,
        }
        print(label, columns, edges, flush=True)
    report = {
        'schema': 'coupled-vector-320-theta10-k4-k6-swap-audit-v1',
        'passed': True,
        'blocks': blocks,
        'proof': ('The two exterior spinor factors carry the same signed raising '
                  'action. Every weight-column edge commutes with their swap. '
                  'The swap is an invertible k4-to-k6 map, so the certified k4 '
                  'highest kernels map to k6 highest kernels. Their dimensions '
                  'equal the independently counted k6 character multiplicities. '
                  'The exterior block sign (-1)^(4*6) is positive.'),
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': ('Abstract scalar and vector9 k6 highest-source validation only. '
                     'Physical target images and full fourth-order closure are separate.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'blocks': blocks}), flush=True)


if __name__ == '__main__':
    main()
