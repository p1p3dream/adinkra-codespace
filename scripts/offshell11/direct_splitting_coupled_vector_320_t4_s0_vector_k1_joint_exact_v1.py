#!/usr/bin/env python3
"""Exact selected t4s0 repair with old and k1 vector-parent channels."""

import gzip
import hashlib
import json
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s0_old_joint_screen_v1 as oldscreen
import direct_splitting_coupled_vector_320_theta2_first_lift_witness_v1 as exact
import direct_splitting_fourform330_d1_320_theta6_image as sextic

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
OLD_SCREEN = BASE/'coupled_vector_320_t4_s0_old_joint_screen_v1.json'
VECTOR = BASE/'coupled_vector_320_t4_s0_vector_k1_selected_image_v1.json'
DEFECT = BASE/'coupled_vector_320_t4_s0_grade012_joint_full_v1.json'
OUT = BASE/'coupled_vector_320_t4_s0_vector_k1_joint_exact_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def unpack(path):
    receipt = json.loads(path.read_text())
    assert receipt['passed']
    payload = ROOT/receipt['payload']
    assert sha(payload) == receipt['payload_sha256']
    with gzip.open(payload, 'rt') as handle:
        data = json.load(handle)
    return receipt, payload, data


def pair_entries(column):
    return {(key, component): value
            for key, pair in column.items()
            for component, value in enumerate(pair) if value}


def main():
    assert not OUT.exists()
    old_screen = json.loads(OLD_SCREEN.read_text())
    assert old_screen['passed'] and old_screen['old_source_channels'] == 142
    vector_receipt, vector_payload, vector_data = unpack(VECTOR)
    defect_receipt, defect_payload, defect_data = unpack(DEFECT)
    old_by_label = {}
    bindings = [OLD_SCREEN, VECTOR, vector_payload, DEFECT, defect_payload,
                Path(__file__)]
    for path in oldscreen.image_receipts():
        _, payload, data = unpack(path)
        for item in data['columns']:
            label = (item['k'], item['branch'], item['copy'])
            column = old_by_label.setdefault(label, {})
            rows = {(a, alpha, mask): (re, im)
                    for a, alpha, mask, re, im in item['rows']}
            assert not set(column) & set(rows)
            column.update(rows)
        bindings.extend((path, payload))
    old_labels = sorted(old_by_label)
    old_columns = [old_by_label[label] for label in old_labels]
    vector_columns = [{(a, alpha, mask): (re, im)
                       for a, alpha, mask, re, im in item['rows']}
                      for item in vector_data['columns']]
    defect = {(a, alpha, mask): (re, im)
              for a, alpha, mask, re, im in defect_data['rows']
              if sextic.selected(a, alpha, mask)}
    assert len(old_columns) == 142 and len(vector_columns) == 2
    columns = old_columns+vector_columns
    ranks = {}
    for prime in (65521, 65537):
        rank, pivots, independent = sextic.rank_with_pivots(columns, prime)
        augmented, _, _ = sextic.rank_with_pivots(columns+[defect], prime)
        ranks[str(prime)] = {'old_plus_vector_k1': rank,
                             'with_residual': augmented}
        if prime == 65521:
            exact_pivots, exact_independent = pivots, independent
    assert ranks['65521'] == ranks['65537']
    assert ranks['65521'] == {'old_plus_vector_k1': 31,
                              'with_residual': 31}
    assert len(exact_pivots) == len(exact_independent) == 31
    matrix = [[columns[j].get(key, (0, 0))[component]
               for j in exact_independent]
              for key, component in exact_pivots]
    rhs = [defect.get(key, (0, 0))[component]
           for key, component in exact_pivots]
    coefficients = exact.solve(matrix, rhs)
    result = defaultdict(Fraction)
    for index, value in zip(exact_independent, coefficients):
        if not value:
            continue
        for key, entry in pair_entries(columns[index]).items():
            result[key] += value*entry
    defect_entries = pair_entries(defect)
    residual = {key: result.get(key, 0)-value
                for key, value in defect_entries.items()
                if result.get(key, 0) != value}
    residual.update({key: value for key, value in result.items()
                     if value and key not in defect_entries})
    assert not residual, list(residual.items())[:5]
    selected_keys = set(defect)
    for column in columns:
        selected_keys.update(column)
    assert len(selected_keys) == vector_receipt['selected_union_keys']
    solution = []
    for index, value in zip(exact_independent, coefficients):
        if value:
            label = (['old', *old_labels[index]] if index < len(old_labels)
                     else ['vector9', 1, index-len(old_labels)])
            solution.append({'channel': label,
                             'coefficient': [value.numerator, value.denominator]})
    assert any(item['channel'][0] == 'vector9' for item in solution)
    report = {'schema': 'coupled-vector-320-t4-s0-vector-k1-joint-exact-v1',
              'passed': True, 'selected_keys': len(selected_keys),
              'old_columns': len(old_columns), 'vector_k1_columns': 2,
              'ranks': ranks, 'solution_terms': solution,
              'nonzero_solution_terms': len(solution),
              'exact_selected_residual_nonzero': len(residual),
              'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
              'boundary': 'Exact solution on the recorded selected rows only. Full target replay, source constraints, other fourth coefficients and irreducibility remain open.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'ranks': ranks, 'terms': len(solution),
                      'vector_terms': [item for item in solution
                                       if item['channel'][0] == 'vector9']}), flush=True)


if __name__ == '__main__':
    main()
