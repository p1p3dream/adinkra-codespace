#!/usr/bin/env python3
"""Exact rank of vector-leading theta2 channels in the coupled 320 parent."""

import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_theta4_separator_v1 as producer
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_type768_physical_source as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
from p06_selector_n1_128_right128_total768_highest import exact_kernel

BASE = producer.BASE
OUT = BASE / 'coupled_vector_320_theta2_leading_v2.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    highest = json.loads(producer.HIGHEST.read_text())
    modules = highest['modules']['2']
    assert highest['passed']
    vector_seed = [{(tuple(rad), tuple(act)): Fraction(value)
                    for rad, act, value in modules['1']['vector9']['basis'][0]}]
    records, dependent = producer.descend_vector(vector_seed)
    phase = json.loads((ROOT / 'docs/11d-offshell-work/P06/'
                        'actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())[
                        'abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = image.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    actions = {a: [[(a, alpha, complex(c[alpha, beta]))
                    for alpha in range(32) if c[alpha, beta]]
                   for beta in range(32)] for a in range(11)}
    transformed = {(i,): {2+axis: coefficient
                          for axis, coefficient in adapter.vector_numerators(i)}
                   for i in range(9)}
    vector_source = image.source_column([row[0] for row in records],
                                        [(i,) for i in range(9)],
                                        transformed, spinor)
    scalar_seed = modules['1']['scalar']['basis'][0]
    one = [[[rad, act, value, 1] for rad, act, value in scalar_seed]]
    sources = [(['vector9', 1, 0], vector_source)]
    sources.extend((['scalar', 1, 0, leg],
                    image.source_column(one, [()], {(): {leg: 1}}, spinor))
                   for leg in (0, 1))
    images = [image.projected_derivative(source, actions, dual_gamma, metric)
              for _, source in sources]
    ranks = {str(p): image.rank_mod(images, p)[0] for p in (65521, 65537)}
    rows = {}
    for j, column in enumerate(images):
        for key, pair in column.items():
            for component, value in enumerate(pair):
                if value:
                    rows.setdefault((key, component), {})[j] = value
    rank, kernel = exact_kernel(rows, 3)
    assert rank == ranks['65521'] == ranks['65537']
    report = {
        'schema': 'direct-splitting-coupled-vector-320-theta2-leading-v2',
        'passed': True,
        'vector_lowering_dependent_paths_checked': dependent,
        'channels': [{'label': label, 'source_support': len(source),
                      'projected_support': len(projected)}
                     for (label, source), projected in zip(sources, images)],
        'projected_coordinate_rows': len(rows),
        'two_prime_ranks': ranks,
        'exact_rank': rank,
        'exact_kernel': kernel,
        'bindings': {str(p.relative_to(ROOT)): sha(p)
                     for p in (producer.HIGHEST, Path(__file__))},
        'boundary': ('The vector theta2 leading map has been computed by '
                     'itself. Its joint kernel with the ten four-form theta2 '
                     'channels and momentum first lift has not been computed; '
                     'no scalar-retention or irreducibility conclusion follows.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'exact_rank': rank, 'kernel_dimension': len(kernel),
                      'rows': len(rows)}))


if __name__ == '__main__':
    main()
