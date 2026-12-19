#!/usr/bin/env python3
"""Exact disjoint-support and rank witness for coupled theta2 leading maps."""

import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_theta2_joint_leading_v1 as joint
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_scalar_gate as scalar

BASE = joint.BASE
OUT = BASE / 'coupled_vector_320_theta2_joint_support_audit_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    receipt = json.loads(joint.OUT.read_text())
    assert receipt['passed'] and receipt['joint_exact_rank'] == 11
    g, c, h = scalar.frame()
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    old, _ = joint.old_images(g, c, h, gamma, metric, dual_gamma)
    vector, _ = joint.vector_images(g, c, h, gamma, metric, dual_gamma)
    old_support = set().union(*(set(column) for column in old))
    new_support = set().union(*(set(column) for column in vector))
    assert not old_support & new_support
    candidate = sorted((key, component) for key in new_support
                       for component in (0, 1)
                       if any(column.get(key, (0, 0))[component]
                              for column in vector))
    chosen = []
    for coordinate in candidate:
        matrix = [[column.get(key, (0, 0))[component]
                   for column in vector]
                  for key, component in chosen+[coordinate]]
        if image.rank_mod([{(0,): tuple(row)} for row in matrix], 65521)[0] > len(chosen):
            chosen.append(coordinate)
        if len(chosen) == 3:
            break
    assert len(chosen) == 3
    minor = [[column.get(key, (0, 0))[component]
              for column in vector] for key, component in chosen]
    determinant = image.determinant_exact(minor)
    assert determinant and determinant % 65521 == image.determinant_mod(minor, 65521)
    assert all(column.get(key, (0, 0)) == (0, 0)
               for column in old for key, _ in chosen)
    assert all(row[10:] == [0, 0, 0]
               for row in receipt['joint_kernel_basis'])
    report = {
        'schema': 'direct-splitting-coupled-vector-320-theta2-joint-support-audit-v1',
        'passed': True,
        'old_nonzero_coordinate_support': len(old_support),
        'vector_nonzero_coordinate_support': len(new_support),
        'support_intersection': 0,
        'vector_rank_three_minor_rows': [[list(key), component]
                                          for key, component in chosen],
        'vector_rank_three_minor_matrix': minor,
        'vector_rank_three_exact_determinant': str(determinant),
        'joint_kernel_vector_components_zero': True,
        'bindings': {str(p.relative_to(ROOT)): sha(p)
                     for p in (joint.OUT, Path(__file__))},
        'boundary': ('Disjoint coordinate support and one exact vector rank '
                     'minor verify the leading direct-sum rank. This does '
                     'not test momentum corrections or higher-degree vector '
                     'leading sectors.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'support_intersection': 0, 'minor_determinant': str(determinant)}))


if __name__ == '__main__':
    main()
