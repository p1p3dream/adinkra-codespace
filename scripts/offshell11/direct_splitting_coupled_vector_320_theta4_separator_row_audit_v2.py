#!/usr/bin/env python3
"""Direct selected-row replay of the coupled-vector theta4 separator screen."""

import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_theta4_separator_v2 as producer
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_type768_physical_source as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = producer.BASE
OUT = BASE / 'coupled_vector_320_theta4_old_separator_row_audit_v2.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def direct_cell(source, c, dual_gamma, metric, axis, alpha, indices):
    triple = sum(1 << x for x in indices)
    raw = []
    for vec in range(11):
        values = np.zeros(32, dtype=complex)
        for beta in range(32):
            if triple >> beta & 1:
                continue
            mask = triple | (1 << beta)
            value = source.get((vec, mask), 0)
            if value:
                orientation = -1 if (triple & ((1 << beta)-1)).bit_count() & 1 else 1
                values += orientation * value * c[:, beta]
        raw.append(values)
    trace = sum((metric[vec] * dual_gamma[vec] @ raw[vec]
                 for vec in range(11)), np.zeros(32, dtype=complex))
    return image.gaussian(11*raw[axis][alpha] -
                          (dual_gamma[axis] @ trace)[alpha])


def main():
    assert not OUT.exists()
    highest = json.loads(producer.HIGHEST.read_text())
    old = json.loads(producer.OLD.read_text())
    prior = json.loads(producer.OUT.read_text())
    assert highest['passed'] and old['passed'] and prior['passed']
    modules = highest['modules']['4']
    seeds = []
    labels = []
    for k in range(5):
        for copy, seed in enumerate(modules[str(k)]['vector9']['basis']):
            seeds.append({(tuple(rad), tuple(act)): Fraction(value)
                          for rad, act, value in seed})
            labels.append(['vector9', k, copy])
    records, dependent = producer.descend_vector(seeds)
    assert dependent == prior['vector_lowering_dependent_paths_checked']
    phase = json.loads((ROOT / 'docs/11d-offshell-work/P06/'
                        'actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())[
                        'abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = image.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    transformed = {(i,): {2+axis: coefficient
                          for axis, coefficient in adapter.vector_numerators(i)}
                   for i in range(9)}
    sources = []
    for j, label in enumerate(labels):
        source = image.source_column([row[j] for row in records],
                                     [(i,) for i in range(9)],
                                     transformed, spinor)
        sources.append((label, source))
    for k in range(5):
        for copy, seed in enumerate(modules[str(k)]['scalar']['basis']):
            one = [[[rad, act, value, 1] for rad, act, value in seed]]
            for leg in (0, 1):
                source = image.source_column(one, [()], {(): {leg: 1}}, spinor)
                sources.append((['scalar', k, copy, leg], source))
    assert len(sources) == 8
    selected = old['compact_rank_witness']['rows']
    weights = [Fraction(x) for x in old['compact_dual_source_separator']]
    results = []
    for (label, source), saved in zip(sources, prior['new_columns']):
        assert label == saved['label'] and len(source) == saved['source_support']
        values = [direct_cell(source, c, dual_gamma, metric, a, alpha, indices)[comp]
                  for a, alpha, indices, comp in selected]
        response = sum(w*v for w, v in zip(weights, values))
        assert [response.numerator, response.denominator] == saved['old_dual_response']
        assert sum(bool(v) for v in values) == saved['active_selected_rows']
        assert response == Fraction(*saved['old_dual_response'])
        # The independent row formula must also hit an actual nonzero image cell.
        actions = {a: [[(a, alpha, complex(c[alpha, beta]))
                        for alpha in range(32) if c[alpha, beta]]
                       for beta in range(32)] for a in range(11)}
        full = image.projected_derivative(source, actions, dual_gamma, metric)
        canary_key = next(iter(full))
        canary = direct_cell(source, c, dual_gamma, metric, *canary_key)
        assert canary == full[canary_key] and canary != (0, 0)
        results.append({'label': label, 'selected_nonzero_rows': sum(bool(v) for v in values),
                        'exact_dual': [response.numerator, response.denominator],
                        'off_selected_positive_canary': [canary_key[0], canary_key[1],
                                                         list(canary_key[2]), list(canary)]})
    report = {
        'schema': 'direct-splitting-coupled-vector-320-theta4-old-separator-row-audit-v2',
        'passed': True,
        'selected_rows_per_column': len(selected),
        'new_vector_correction_columns': len(results),
        'scalar_leg_responses_nonzero': sum(1 for x in results if x['label'][0]=='scalar' and x['exact_dual'][0] != 0) == 4,
        'off_selected_positive_canaries': len(results),
        'columns': results,
        'bindings': {str(p.relative_to(ROOT)): sha(p)
                     for p in (producer.HIGHEST, producer.OLD, producer.OUT,
                               Path(__file__))},
        'boundary': ('Direct row formula audits the previous selected-row screen, '
                     'including positive cells outside the selected rows. It does '
                     'not include vector-leading theta2 modes or prove the full '
                     'coupled-parent first-lift rank.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'columns': len(results), 'positive_canaries': len(results)}))


if __name__ == '__main__':
    main()
