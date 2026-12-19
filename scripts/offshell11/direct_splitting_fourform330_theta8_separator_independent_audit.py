#!/usr/bin/env python3
"""Exact θ8 separator replay directly from abstract transport records.

Only the 62 tested output coordinates are accumulated. This does not read the
producer's selected-image column payloads.
"""
from __future__ import annotations

import gzip
import hashlib
import itertools
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts/offshell11'))
import direct_splitting_fourform330_d1_320_theta4_image as primal
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import vector_grade14_transverse_scalar_coordinate_charge_dual as charge

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
PRIMARY = BASE / 'theta8_exact_separator.json'
SECOND = BASE / 'theta8_two_scalar_separators.json'
RESIDUAL = BASE / 'theta7_residual_sparse.json.gz'
SECOND_MODE = '--second' in sys.argv[1:]
OUT = BASE / ('theta8_second_separator_independent_audit.json' if SECOND_MODE
              else 'theta8_exact_separator_independent_audit.json')


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def add(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
    return a[0] + b[0], a[1] + b[1]


def mul(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def inversion(labels: tuple[int, ...]) -> int:
    if len(labels) != len(set(labels)):
        raise AssertionError('physical spinor collision')
    return -1 if sum(labels[i] > labels[j] for i in range(len(labels))
                     for j in range(i+1, len(labels))) & 1 else 1


def target_template(rows, weights, actions):
    """For each external form and source mask, return λ on real/imag input."""
    desired = [(a, alpha, mask, z, weight)
               for (a, alpha, mask, z), weight in zip(rows, weights)]
    template = {}
    for form, by_beta in actions.items():
        lookups = [ {(a, alpha): primal.gaussian(c)
                     for a, alpha, c in entries} for entries in by_beta ]
        terms = defaultdict(lambda: (0, 0))
        for a, alpha, target, component, weight in desired:
            for beta in range(32):
                bit = 1 << beta
                if target & bit:
                    continue
                c = lookups[beta].get((a, alpha))
                if c is None:
                    continue
                source = target | bit
                parity = -1 if (source & (bit-1)).bit_count() & 1 else 1
                u, v = c
                delta = (u, -v) if component == 0 else (v, u)
                old = terms[source]
                terms[source] = (old[0] + weight * parity * delta[0],
                                 old[1] + weight * parity * delta[1])
        template[form] = {mask: pair for mask, pair in terms.items() if pair != (0, 0)}
    return template


def external_response(length, branch, template):
    exts = list(itertools.combinations(range(9), length))
    index = {ext: i for i, ext in enumerate(exts)}
    response = [defaultdict(lambda: (0, 0)) for _ in exts]
    for ext in exts:
        paired, metric = primal.inverse_form_metric(ext)
        slot = response[index[paired]]
        for form, coefficient in primal.vector_transport(ext, branch).items():
            t = primal.gaussian(coefficient)
            for mask, (a, b) in template.get(form, {}).items():
                old = slot[mask]
                slot[mask] = (old[0] + metric * (a * t[0] + b * t[1]),
                              old[1] + metric * (-a * t[1] + b * t[0]))
    return [{mask: pair for mask, pair in slot.items() if pair != (0, 0)}
            for slot in response]


def column_lambda(payload, source_index, response, spinor):
    maximum_denominator = max((record[3] for row in payload['rows']
                               for record in row[source_index]), default=1)
    assert maximum_denominator > 0
    numerator = 0
    absolute_sum = 0
    maximum_term = 0
    contributing_terms = 0
    mutation = None
    for ext_index, row in enumerate(payload['rows']):
        slot = response[ext_index]
        if not slot:
            continue
        for record_index, (radical, active, source_num, source_den) in enumerate(row[source_index]):
            mapped = [spinor[0][i] for i in radical] + [spinor[1][i] for i in active]
            labels = tuple(label for label, _ in mapped)
            source_mask = sum(1 << label for label in labels)
            weights = slot.get(source_mask)
            if weights is None:
                continue
            phase = (inversion(labels), 0)
            for _, factor in mapped:
                phase = mul(phase, factor)
            assert maximum_denominator % source_den == 0
            scale = source_num * (maximum_denominator // source_den)
            term = scale * (weights[0] * phase[0] + weights[1] * phase[1])
            numerator += term
            absolute_sum += abs(term)
            maximum_term = max(maximum_term, abs(term))
            if term:
                contributing_terms += 1
                if mutation is None:
                    mutation = {'external_row': ext_index,
                                'source_record': record_index,
                                'original_numerator': source_num,
                                'denominator': source_den,
                                'doubling_delta_numerator': term}
    assert numerator % maximum_denominator == 0
    return numerator // maximum_denominator, {
        'common_denominator': maximum_denominator,
        'contributing_terms': contributing_terms,
        'maximum_scaled_term': maximum_term,
        'absolute_scaled_sum': absolute_sum,
        'one_record_mutation': mutation,
    }


def main() -> None:
    primary = json.loads(PRIMARY.read_text())
    assert primary['passed']
    second = json.loads(SECOND.read_text()) if SECOND_MODE else None
    if second is not None:
        assert second['passed']
        separator = second['second_separator']
        expected_response = second['second_first_residual_response']
    else:
        separator = primary
        expected_response = primary['residual_response']
    rows = [tuple(row) for row in separator['rows']]
    weights = separator['integer_functional']
    assert len(rows) == len(weights) == (63 if SECOND_MODE else 62)
    with gzip.open(RESIDUAL, 'rt') as handle:
        all_rows = json.load(handle)['rows']
    residual = {(a, alpha, mask, z): value
                for i, (a, alpha, mask, re, im) in enumerate(all_rows)
                if i % 64 == 0 for z, value in enumerate((re, im)) if value}
    direct_response = sum(weight * residual.get(key, 0)
                          for key, weight in zip(rows, weights))
    assert direct_response == expected_response
    phase = json.loads((ROOT / 'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())['abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = primal.spinor_maps(g, c, phase, charge.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]] + h
    metric = [1, -1] + [1] * 9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    actions = sextic.projected_actions(gamma, c, metric, dual_gamma)
    template = target_template(rows, weights, actions)
    labels = set()
    checks = []
    seen = {}
    response_cache = {}
    source_receipt_paths = []
    for path in sorted(BASE.glob('theta8_transport_k*_*.json')):
        data = json.loads(path.read_text())
        if data.get('schema') != 'direct-splitting-fourform330-320-theta8-transport-v1':
            continue
        source_receipt_paths.append(path)
        k, label = data['k'], data['label']
        length = lowering.LENGTHS[label]
        branches = ('84p', '84n') if label == '84' else (label,)
        with gzip.open(ROOT / data['payload'], 'rt') as handle:
            payload = json.load(handle)
        for branch in branches:
            cache_key = (length, branch)
            if cache_key not in response_cache:
                response_cache[cache_key] = external_response(length, branch, template)
            response = response_cache[cache_key]
            for source_index, copy in enumerate(data['copies']):
                key = (k, branch, copy)
                value, bounds = column_lambda(payload, source_index, response, spinor)
                assert value == 0, (key, value)
                if key in seen:
                    assert seen[key] == value
                    continue
                seen[key] = value
                labels.add(key)
                checks.append({'label': list(key), 'lambda': value, **bounds})
        print(path.name, len(checks), flush=True)
    structural_path = BASE / 'theta8_structural_support.json'
    structural_audit_path = BASE / 'theta8_structural_support_independent_audit.json'
    structural = json.loads(structural_path.read_text())
    structural_audit = json.loads(structural_audit_path.read_text())
    assert structural_audit['passed']
    assert structural_audit['possible_residual_coordinates'] == structural['possible_residual_coordinates']
    for k, label in ((4, '126'), (5, '84')):
        assert structural['possible_residual_coordinates'][str(k)][label] == 0
        highest = json.loads((BASE / f'theta8_highest_k{k}_{label}.json').read_text())
        branches = ('84p', '84n') if label == '84' else (label,)
        for branch in branches:
            for copy in range(highest['multiplicity']):
                key = (k, branch, copy)
                assert key not in labels
                labels.add(key)
                checks.append({'label': list(key), 'lambda': 0,
                               'common_denominator': 1,
                               'contributing_terms': 0,
                               'maximum_scaled_term': 0,
                               'absolute_scaled_sum': 0,
                               'one_record_mutation': None,
                               'structural_zero_on_all_selected_rows': True})
    assert len(checks) == 212
    assert {k: sum(label[0] == k for label in labels) for k in (2, 3, 4, 5)} == {
        2: 32, 3: 57, 4: 66, 5: 57}
    nontrivial = [x for x in checks if x['one_record_mutation'] is not None]
    assert nontrivial
    if not SECOND_MODE:
        assert max(abs(x) for x in weights) == primary['maximum_functional_coefficient']
    report = {
        'schema': 'direct-splitting-fourform330-320-theta8-' +
                  ('second-' if SECOND_MODE else '') + 'separator-independent-audit-v1',
        'passed': True,
        'primary_sha256': sha(PRIMARY),
        'two_separator_sha256': sha(SECOND) if SECOND_MODE else None,
        'residual_sha256': sha(RESIDUAL),
        'source_channels': len(checks),
        'source_labels_by_k': {str(k): sum(label[0] == k for label in labels)
                               for k in (2, 3, 4, 5)},
        'all_exact_source_lambda_zero': True,
        'residual_response': direct_response,
        'nontrivial_source_columns': len(nontrivial),
        'maximum_scaled_term': max(x['maximum_scaled_term'] for x in checks),
        'maximum_absolute_scaled_accumulator_bound': max(x['absolute_scaled_sum'] for x in checks),
        'one_record_doubling_mutation': nontrivial[0]['one_record_mutation'],
        'source_transport_receipt_count': len(source_receipt_paths),
        'source_channels_from_original_transport': 161,
        'source_channels_by_independent_structural_zero': 51,
        'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                         for path in (PRIMARY, *( (SECOND,) if SECOND_MODE else () ),
                                      RESIDUAL, structural_path, structural_audit_path,
                                      *source_receipt_paths)},
        'scope': 'Exact independent compact-row functional replay directly from 161 original abstract transport channels, inverse external Gram and Spin9-to-physical spinor map. The other 51 channels are bound to a separate all-residual-row structural-zero audit. Selected-image column payloads are not used. The first separator excludes an eighth-degree correction to one fixed scalar-positive sixth-degree symbol; the second is tested here only as source annihilator and first-residual control. Full 23D pullback remains separate.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT), len(nontrivial), direct_response)


if __name__ == '__main__':
    main()
