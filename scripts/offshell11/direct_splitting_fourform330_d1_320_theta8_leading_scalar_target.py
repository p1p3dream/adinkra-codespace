#!/usr/bin/env python3
"""Build the two invariant theta-six scalar target tensors exactly."""
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import p06_grade24_h3_type768_highest_gate as spin
from p06_selector_n1_128_right128_total768_highest import exact_kernel, add
from direct_splitting_fourform330_d1_320_theta6_highest import sign
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
import direct_splitting_fourform330_d1_320_theta4_scalar_target_basis as target4

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
OUT = BASE / 'theta8_leading_scalar_target.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    # The scalar in Λ⁶(16⊕16) occurs only in Λ³16⊗Λ³16.
    triples = list(itertools.combinations(range(16), 3))
    weights = {triple: tuple(sum(spin.sw(i)[a] for i in triple)
                             for a in range(4)) for triple in triples}
    by_weight = defaultdict(list)
    for triple, weight in weights.items():
        by_weight[weight].append(triple)
    columns = [(radical, active) for radical in triples
               for active in by_weight[tuple(-x for x in weights[radical])]]
    rows = defaultdict(dict)
    for col, (radical, active) in enumerate(columns):
        for root in range(4):
            for factor, items in enumerate((radical, active)):
                for slot, old in enumerate(items):
                    moved = spin.spin_raise(old, root)
                    if moved is None:
                        continue
                    changed = items[:slot] + (moved,) + items[slot+1:]
                    orientation = sign(changed)
                    if not orientation:
                        continue
                    key = ((root, tuple(sorted(changed)), active) if factor == 0
                           else (root, radical, tuple(sorted(changed))))
                    add(rows, key, col, orientation)
    rank, basis = exact_kernel(rows, len(columns))
    if len(basis) != 2:
        raise AssertionError(('scalar multiplicity', len(basis)))
    for vector in basis:
        if any(sum(value*vector[col] for col, value in row.items())
               for row in rows.values()):
            raise AssertionError('raising residual')
    phase = json.loads(ROOT.joinpath(
        'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    ).read_text())['abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    maps = image.spinor_maps(g, c, phase, cd.charge_dual())
    physical = []
    for vector in basis:
        output = defaultdict(complex)
        for (radical, active), coefficient in zip(columns, vector):
            if not coefficient:
                continue
            mapped = [maps[0][i] for i in radical] + [maps[1][i]
                                                           for i in active]
            labels = [i for i, _ in mapped]
            orientation = sign(labels)
            if not orientation:
                raise AssertionError('spinor collision')
            value = complex(coefficient * orientation)
            for _, factor in mapped:
                value *= complex(*factor)
            output[sum(1 << i for i in labels)] += value
        output = {mask: value for mask, value in output.items() if value}
        if any((mask & 65535).bit_count() != 3 for mask in output):
            raise AssertionError('target radical grade')
        physical.append(output)
    all36 = {f'{i},{j}': [target4.lie_residual(column, h, i, j)
                         for column in physical]
             for i, j in itertools.combinations(range(9), 2)}
    if any(any(residuals) for residuals in all36.values()):
        raise AssertionError('physical Lie residual')
    pair = None
    keys = sorted(set(physical[0]) | set(physical[1]))
    for a in keys:
        for b in keys:
            if b <= a:
                continue
            x0, x1 = physical[0].get(a, 0), physical[1].get(a, 0)
            y0, y1 = physical[0].get(b, 0), physical[1].get(b, 0)
            determinant = x0*y1-x1*y0
            if determinant:
                pair = (a, b, determinant)
                break
        if pair:
            break
    if pair is None:
        raise AssertionError('no coordinate pair')
    a, b, determinant = pair
    report = {
        'schema': 'direct-splitting-fourform330-320-theta8-leading-scalar-target-v1',
        'passed': True,
        'abstract_weight_zero_columns': len(columns),
        'raising_rows': len(rows),
        'raising_rank': rank,
        'invariant_dimension': len(basis),
        'abstract_basis_supports': [sum(bool(x) for x in v) for v in basis],
        'physical_basis_supports': [len(v) for v in physical],
        'physical_basis': [[[mask, *image.gaussian(value)]
                            for mask, value in sorted(v.items())]
                           for v in physical],
        'all36_physical_lie_residuals': all36,
        'coordinate_masks': [a, b],
        'coordinate_matrix': [[list(image.gaussian(v.get(mask, 0)))
                               for v in physical] for mask in (a, b)],
        'coordinate_determinant': list(image.gaussian(determinant)),
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in (
            cd.GAMMA, cd.SCREEN,
            ROOT / 'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json',
        )},
        'boundary': 'Complete two-dimensional Spin9-invariant theta-six target '
                    'basis and detecting coordinate pair for the theta-eight '
                    'leading L330 symbol. No degree-eight source kernel or '
                    'momentum lift is tested here.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'columns': len(columns),
                      'rank': rank, 'supports': report['physical_basis_supports'],
                      'coordinate_masks': [a,b],
                      'determinant': report['coordinate_determinant']}), flush=True)


if __name__ == '__main__':
    main()
