#!/usr/bin/env python3
"""Joint four-form/vector theta2 leading kernel for the coupled 320 equation."""

import hashlib
import json
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_theta4_separator_v1 as producer
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_d1_320_null_lowtype as old_low
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_type768_physical_source as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
from p06_selector_n1_128_right128_total768_highest import exact_kernel

BASE = producer.BASE
OUT = BASE / 'coupled_vector_320_theta2_joint_leading_v2.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def vector_images(g, c, h, gamma, metric, dual_gamma):
    highest = json.loads(producer.HIGHEST.read_text())['modules']['2']
    seed = [{(tuple(rad), tuple(act)): Fraction(value)
             for rad, act, value in highest['1']['vector9']['basis'][0]}]
    records, dependent = producer.descend_vector(seed)
    phase = json.loads((ROOT / 'docs/11d-offshell-work/P06/'
                        'actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())[
                        'abstract_spinor_phase_from_physical']
    spinor = image.spinor_maps(g, c, phase, cd.charge_dual())
    transformed = {(i,): {2+axis: coefficient
                          for axis, coefficient in adapter.vector_numerators(i)}
                   for i in range(9)}
    sources = [image.source_column([row[0] for row in records],
                                   [(i,) for i in range(9)],
                                   transformed, spinor)]
    one = [[[rad, act, value, 1]
            for rad, act, value in highest['1']['scalar']['basis'][0]]]
    sources.extend(image.source_column(one, [()], {(): {leg: 1}}, spinor)
                   for leg in (0, 1))
    actions = {a: [[(a, alpha, complex(c[alpha, beta]))
                    for alpha in range(32) if c[alpha, beta]]
                   for beta in range(32)] for a in range(11)}
    projected = [image.projected_derivative(source, actions, dual_gamma, metric)
                 for source in sources]
    columns = [{(a, alpha, indices[0]): value
                for (a, alpha, indices), value in column.items()}
               for column in projected]
    return columns, dependent


def old_images(g, c, h, gamma, metric, dual_gamma):
    result = []
    lvalues = []
    for channel in old_low.channel_sources(g, c, h):
        u = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        lvalue = 0j
        for forms, J in channel:
            for ext, coefficient in forms:
                B, U = jet.matrices(gamma, c, metric, ext)
                lvalue += coefficient*sum(B[a, b]*J[a, b]
                                            for a in range(32) for b in range(a+1,32))
                for a in ext:
                    u[a] += coefficient*U[a]@J
        projected, _ = jet.project(u, dual_gamma, metric)
        result.append({(a, row, col): old_low.z(projected[a][row, col])
                       for a in range(11) for row in range(32) for col in range(32)
                       if projected[a][row, col]})
        lvalues.append(old_low.z(lvalue))
    return result, lvalues


def main():
    assert not OUT.exists()
    old_receipt = json.loads(old_low.OUT.read_text())
    vector_receipt = json.loads(BASE.joinpath('coupled_vector_320_theta2_leading_v2.json').read_text())
    assert old_receipt['passed'] and vector_receipt['passed']
    g, c, h = scalar.frame()
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    old, lvalues = old_images(g, c, h, gamma, metric, dual_gamma)
    vector, dependent = vector_images(g, c, h, gamma, metric, dual_gamma)
    assert len(old) == 10 and len(vector) == 3
    assert lvalues == [tuple(x) for x in old_receipt['L330_values']]
    assert dependent == vector_receipt['vector_lowering_dependent_paths_checked']
    assert [len(x) for x in vector] == [x['projected_support']
                                      for x in vector_receipt['channels']]
    columns = old+vector
    rows = defaultdict(dict)
    for j, column in enumerate(columns):
        for key, pair in column.items():
            for component, value in enumerate(pair):
                if value:
                    rows[(key, component)][j] = value
    rank, kernel = exact_kernel(rows, 13)
    assert len(kernel) == 13-rank
    scalar_values = [[sum(row[j]*lvalues[j][component] for j in range(10))
                      for component in (0, 1)] for row in kernel]
    scalar_rank = image.rank_mod([{(0,): tuple(v)} for v in scalar_values], 65521)[0]
    report = {
        'schema': 'direct-splitting-coupled-vector-320-theta2-joint-leading-v2',
        'passed': True,
        'old_fourform_channels': 10,
        'new_vector_channels': 3,
        'joint_coordinate_rows': len(rows),
        'old_rank': old_receipt['exact_rank'],
        'vector_rank': vector_receipt['exact_rank'],
        'joint_exact_rank': rank,
        'joint_kernel_dimension': len(kernel),
        'joint_kernel_basis': kernel,
        'joint_kernel_L330_values': scalar_values,
        'scalar_rank_on_joint_kernel_mod_65521': scalar_rank,
        'bindings': {str(p.relative_to(ROOT)): sha(p)
                     for p in (old_low.OUT, producer.HIGHEST,
                               BASE/'coupled_vector_320_theta2_leading_v2.json',
                               Path(__file__))},
        'boundary': ('Exact leading symbol at fixed nonzero null momentum. '
                     'The p-linear defect and eight vector theta4 correction '
                     'columns have not yet been solved together. Nonzero '
                     'leading scalar is not a local construction or quotient.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'rank': rank, 'kernel_dimension': len(kernel),
                      'scalar_rank_mod_65521': scalar_rank}))


if __name__ == '__main__':
    main()
