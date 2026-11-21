#!/usr/bin/env python3
"""Screen the genuine vector-parent theta4 columns against the old dual."""

import hashlib
import itertools
import json
import sys
from collections import deque
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_lowering as lower
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_type768_physical_source as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
HIGHEST = BASE / 'coupled_vector_320_theta2_theta4_highest_v1.json'
OLD = BASE / 'theta4_image.json'
OUT = BASE / 'coupled_vector_320_theta4_old_separator_v2.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def descend_vector(seeds):
    """Transport the single vector highest state to all nine weight states."""
    queue = deque([({(0,): Fraction(1)}, seeds, ())])
    basis = {}
    dependent = 0
    while queue:
        ext, sources, path = queue.popleft()
        e = dict(ext)
        s = [dict(x) for x in sources]
        while e:
            pivot = min(e)
            if pivot not in basis:
                break
            prior_e, prior_s = basis[pivot]
            factor = e[pivot]
            lower.subtract(e, prior_e, factor)
            for dest, prior in zip(s, prior_s):
                lower.subtract(dest, prior, factor)
        if not e:
            assert all(not x for x in s), path
            dependent += 1
            continue
        pivot = min(e)
        factor = e[pivot]
        e = {k: v/factor for k, v in e.items()}
        s = [{k: v/factor for k, v in x.items()} for x in s]
        basis[pivot] = (e, s)
        for root in range(4):
            nxt = lower.ext_lower(ext, root)
            if nxt:
                queue.append((nxt, [lower.source_lower(x, root)
                                    for x in sources], path+(root,)))
    assert len(basis) == 9
    standard = []
    for i in range(9):
        remaining = {(i,): Fraction(1)}
        result = [{} for _ in seeds]
        while remaining:
            pivot = min(remaining)
            prior_e, prior_s = basis[pivot]
            factor = remaining[pivot]
            lower.subtract(remaining, prior_e, factor)
            for dest, prior in zip(result, prior_s):
                for key, value in prior.items():
                    lower.put(dest, key, factor*value)
        standard.append([[[list(rad), list(act), v.numerator, v.denominator]
                          for (rad, act), v in sorted(x.items())]
                         for x in result])
    return standard, dependent


def main():
    assert not OUT.exists()
    highest = json.loads(HIGHEST.read_text())
    old = json.loads(OLD.read_text())
    assert highest['passed'] and old['passed']
    modules = highest['modules']['4']
    vector_seeds = []
    labels = []
    for k in range(5):
        for copy, seed in enumerate(modules[str(k)]['vector9']['basis']):
            vector_seeds.append({(tuple(rad), tuple(act)): Fraction(v)
                                 for rad, act, v in seed})
            labels.append(['vector9', k, copy])
    assert len(vector_seeds) == 4
    records, dependent = descend_vector(vector_seeds)
    scalar_seeds = []
    for k in range(5):
        for copy, seed in enumerate(modules[str(k)]['scalar']['basis']):
            scalar_seeds.append((k, copy, [[[rad, act, v, 1]
                                          for rad, act, v in seed]]))
    assert len(scalar_seeds) == 2
    phase = json.loads((ROOT / 'docs/11d-offshell-work/P06/'
                        'actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())[
                        'abstract_spinor_phase_from_physical']
    g, c, _ = scalar.frame()
    spinor = image.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]] + scalar.frame()[2]
    metric = [1, -1] + [1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    actions = {axis: [[(axis, alpha, complex(c[alpha, beta]))
                        for alpha in range(32) if c[alpha, beta]]
                       for beta in range(32)] for axis in range(11)}
    columns = []
    for j, label in enumerate(labels):
        transformed = {(i,): {2+axis: coefficient
                              for axis, coefficient in adapter.vector_numerators(i)}
                       for i in range(9)}
        source = image.source_column([row[j] for row in records],
                                     [(i,) for i in range(9)],
                                     transformed, spinor)
        columns.append((label, source))
    for k, copy, one_record in scalar_seeds:
        for leg in (0, 1):
            source = image.source_column(one_record, [()], {(): {leg: 1}}, spinor)
            columns.append((['scalar', k, copy, leg], source))
    assert len(columns) == 8
    pivot_rows = old['compact_rank_witness']['rows']
    separator = [Fraction(x) for x in old['compact_dual_source_separator']]
    assert len(pivot_rows) == len(separator) == 26
    results = []
    for label, source in columns:
        projected = image.projected_derivative(source, actions, dual_gamma, metric)
        values = []
        for axis, alpha, indices, component in pivot_rows:
            values.append(projected.get((axis, alpha, tuple(indices)), (0, 0))[component])
        response = sum(w*v for w, v in zip(separator, values))
        results.append({'label': label, 'source_support': len(source),
                        'projected_support': len(projected),
                        'old_dual_response': [response.numerator, response.denominator],
                        'active_selected_rows': sum(bool(x) for x in values)})
        print(label, response, len(source), len(projected), flush=True)
    report = {
        'schema': 'direct-splitting-coupled-vector-320-theta4-old-separator-v2',
        'passed': True,
        'old_scalar_obstruction_values': old['defect_obstruction_values'],
        'vector_lowering_dependent_paths_checked': dependent,
        'new_columns': results,
        'any_column_escapes_old_dual': any(x['old_dual_response'][0]
                                            for x in results),
        'bindings': {str(p.relative_to(ROOT)): sha(p)
                     for p in (HIGHEST, OLD, lower.OUT,
                               Path(image.__file__), Path(__file__))},
        'boundary': ('This tests only the prior exact 26-row separator against '
                     'new vector-parent theta4 corrections for the coupled '
                     'equation T330(U4)+lambda P320 D Ua=0. A nonzero response '
                     'only removes that one obstruction. Complete first-lift '
                     'rank, independent replay and physical quotient remain open.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'any_escape': report['any_column_escapes_old_dual']}))


if __name__ == '__main__':
    main()
