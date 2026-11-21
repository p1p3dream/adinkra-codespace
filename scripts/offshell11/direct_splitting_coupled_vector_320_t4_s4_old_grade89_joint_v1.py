#!/usr/bin/env python3
"""Exact old-parent correction on selected pure-fourth target grades eight and nine."""

import gzip
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_theta2_first_lift_witness_v1 as exact
import direct_splitting_fourform330_d1_320_theta6_image as sextic

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
DEFECT = BASE/'coupled_vector_320_t4_s4_selected_defect_merged_v1.json'
GRADE9 = BASE/'coupled_vector_320_t4_s4_grade9_spill_v1.json'
OUT = BASE/'coupled_vector_320_t4_s4_old_grade89_joint_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    defect_receipt = json.loads(DEFECT.read_text())
    grade9_receipt = json.loads(GRADE9.read_text())
    assert defect_receipt['passed'] and grade9_receipt['passed']
    defect_payload = ROOT/defect_receipt['payload']
    grade9_payload = ROOT/grade9_receipt['payload']
    assert sha(defect_payload) == defect_receipt['payload_sha256']
    assert sha(grade9_payload) == grade9_receipt['payload_sha256']
    with gzip.open(defect_payload, 'rt') as handle:
        defect = {(a, alpha, mask): (re, im)
                  for a, alpha, mask, re, im in json.load(handle)['rows']
                  if (mask & 0xffff).bit_count() == 8}
    with gzip.open(grade9_payload, 'rt') as handle:
        guard9 = {(a, alpha, mask) for a, alpha, mask, _, _
                  in json.load(handle)['rows']}
    assert len(defect) == 13509 and len(guard9) == 538
    columns = {}
    bindings = [DEFECT, defect_payload, GRADE9, grade9_payload, Path(__file__)]
    for target_grade in (8, 9):
        for k in ((8, 9) if target_grade == 8 else (9, 10)):
            for label in ('36', '84', '126'):
                if k == 10 and label == '126':
                    continue
                receipt_path = BASE/f'coupled_vector_320_t4_s4_old_grade{target_grade}_image_k{k}_{label}_v1.json'
                receipt = json.loads(receipt_path.read_text())
                assert receipt['passed']
                payload_path = ROOT/receipt['payload']
                assert sha(payload_path) == receipt['payload_sha256']
                with gzip.open(payload_path, 'rt') as handle:
                    batch = json.load(handle)['columns']
                for item in batch:
                    channel = (item['k'], item['branch'], item['copy'])
                    column = columns.setdefault(channel, {})
                    rows = {(a, alpha, mask): (re, im)
                            for a, alpha, mask, re, im in item['rows']}
                    assert not set(column) & set(rows)
                    column.update(rows)
                bindings.extend((receipt_path, payload_path))
    labels = sorted(columns)
    images = [columns[key] for key in labels]
    assert len(images) == 64
    assert all((mask & 0xffff).bit_count() in (8, 9)
               for image in images for _, _, mask in image)
    ranks = {}
    for prime in (65521, 65537):
        rank, pivots, chosen = sextic.rank_with_pivots(images, prime)
        augmented, _, _ = sextic.rank_with_pivots(images+[defect], prime)
        ranks[str(prime)] = {'old_image': rank, 'with_defect': augmented}
        if prime == 65521:
            rows, independent = pivots, chosen
    assert all(x == {'old_image': 17, 'with_defect': 17} for x in ranks.values())
    matrix = [[images[j].get(key, (0, 0))[component]
               for j in independent] for key, component in rows]
    rhs = [-defect.get(key, (0, 0))[component] for key, component in rows]
    solution = exact.solve(matrix, rhs)
    support = set(defect)|guard9
    for j, factor in zip(independent, solution):
        if factor:
            support.update(images[j])
    residual = []
    for key in support:
        for component in (0, 1):
            value = Fraction(defect.get(key, (0, 0))[component])
            value += sum(factor*images[j].get(key, (0, 0))[component]
                         for j, factor in zip(independent, solution) if factor)
            if value:
                residual.append((key, component, value))
                if len(residual) >= 5:
                    break
        if len(residual) >= 5:
            break
    assert not residual, residual
    terms = [[j, *labels[j], value.numerator, value.denominator]
             for j, value in zip(independent, solution) if value]
    report = {'schema': 'coupled-vector-320-t4-s4-old-grade89-joint-v1',
              'passed': True, 'old_source_channels': len(images),
              'selected_grade8_defect_keys': len(defect),
              'selected_grade9_guard_keys': len(guard9),
              'ranks': ranks, 'exact_solution_terms': terms,
              'exact_selected_grade8_residual_zero': True,
              'exact_selected_grade9_guard_zero': True,
              'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
              'boundary': 'Joint exact zero only on the recorded selected grade-eight defect and grade-nine spill keys. Grade-seven spill, other grade-nine rows, full coordinates, vector channels and remaining fourth coefficients remain open.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'ranks': ranks, 'terms': terms}))


if __name__ == '__main__':
    main()
