#!/usr/bin/env python3
"""Exact leading-symbol rank of all eight theta4 vector-parent channels."""

import hashlib
import json
import sys
from collections import defaultdict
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
OUT = BASE / 'coupled_vector_320_theta4_leading_rank_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    modules = json.loads(producer.HIGHEST.read_text())['modules']['4']
    seeds = []
    labels = []
    for k in range(5):
        for copy, seed in enumerate(modules[str(k)]['vector9']['basis']):
            seeds.append({(tuple(rad), tuple(act)): Fraction(value)
                          for rad, act, value in seed})
            labels.append(['vector9', k, copy])
    records, dependent = producer.descend_vector(seeds)
    phase = json.loads((ROOT / 'docs/11d-offshell-work/P06/'
                        'actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())[
                        'abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = image.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    actions = {a: [[(a, beta, 1)] for beta in range(32)] for a in range(11)}
    transformed = {(i,): {2+axis: coefficient
                          for axis, coefficient in adapter.vector_numerators(i)}
                   for i in range(9)}
    sources = []
    for j, label in enumerate(labels):
        sources.append((label, image.source_column([row[j] for row in records],
                                                    [(i,) for i in range(9)],
                                                    transformed, spinor)))
    for k in range(5):
        for copy, seed in enumerate(modules[str(k)]['scalar']['basis']):
            one = [[[rad, act, value, 1] for rad, act, value in seed]]
            for leg in (0, 1):
                sources.append((['scalar', k, copy, leg],
                                image.source_column(one, [()],
                                                    {(): {leg: 1}}, spinor)))
    assert len(sources) == 8
    projected = [image.projected_derivative(source, actions, dual_gamma, metric)
                 for _, source in sources]
    rows = defaultdict(dict)
    for j, column in enumerate(projected):
        for key, pair in column.items():
            for component, value in enumerate(pair):
                if value:
                    rows[(key, component)][j] = value
    exact_rank, kernel = exact_kernel(rows, 8)
    ranks = {str(p): image.rank_mod(projected, p)[0] for p in (65521, 65537)}
    assert exact_rank == ranks['65521'] == ranks['65537']
    report = {
        'schema': 'direct-splitting-coupled-vector-320-theta4-leading-rank-v1',
        'passed': True,
        'channels': [{'label': label, 'source_support': len(source),
                      'projected_support': len(target)}
                     for (label, source), target in zip(sources, projected)],
        'vector_lowering_dependent_paths_checked': dependent,
        'projected_coordinate_rows': len(rows),
        'exact_rank': exact_rank,
        'exact_kernel': kernel,
        'two_prime_ranks': ranks,
        'bindings': {str(p.relative_to(ROOT)): sha(p)
                     for p in (producer.HIGHEST, producer.OUT, Path(__file__))},
        'boundary': ('Only the stand-alone vector theta4 projected leading '
                     'map is ranked. The joint four-form/vector theta4 '
                     'leading kernel, its scalar reading and its first '
                     'momentum lift are not computed.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'exact_rank': exact_rank, 'kernel_dimension': len(kernel),
                      'rows': len(rows)}))


if __name__ == '__main__':
    main()
