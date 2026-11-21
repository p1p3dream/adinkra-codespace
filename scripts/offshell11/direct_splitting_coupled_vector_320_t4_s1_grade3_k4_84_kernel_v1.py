#!/usr/bin/env python3
"""Exact selected grade-three null directions in the old k4 84 family."""

import gzip
import hashlib
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_theta2_first_lift_witness_v1 as exact
import direct_splitting_fourform330_d1_320_theta6_image as sextic

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
GROUPS = ((0, 3), (3, 8), (8, 12), (12, 16),
          (16, 20), (20, 24), (24, 28), (28, 32))
OUT = BASE/'coupled_vector_320_t4_s1_grade3_k4_84_kernel_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def primitive(coefficients):
    scale = math.lcm(*(value.denominator for value in coefficients.values()))
    result = {j: int(value*scale) for j, value in coefficients.items() if value}
    divisor = math.gcd(*result.values())
    result = {j: value//divisor for j, value in result.items()}
    first = min(result)
    if result[first] < 0:
        result = {j: -value for j, value in result.items()}
    return result


def exact_zero(columns, direction):
    out = {}
    for j, factor in direction.items():
        for key, pair in columns[j].items():
            slot = out.setdefault(key, [0, 0])
            slot[0] += factor*pair[0]
            slot[1] += factor*pair[1]
    return not any(re or im for re, im in out.values())


def main():
    assert not OUT.exists()
    bindings = [Path(__file__), Path(exact.__file__), Path(sextic.__file__)]
    columns = {'84p': [], '84n': []}
    labels = {'84p': [], '84n': []}
    for start, stop in GROUPS:
        path = BASE/f'coupled_vector_320_t4_s1_grade3_old_k4_84_{start}_{stop}_probe_v1.json'
        receipt = json.loads(path.read_text())
        assert receipt['passed']
        payload = ROOT/receipt['payload']
        assert sha(payload) == receipt['payload_sha256']
        bindings.extend((path, payload))
        with gzip.open(payload, 'rt') as handle:
            batch = json.load(handle)['columns']
        for item in batch:
            branch = item['branch']
            assert item['k'] == 4 and branch in columns
            columns[branch].append({(a, alpha, mask): (re, im)
                                    for a, alpha, mask, re, im in item['rows']})
            labels[branch].append(item['copy'])
    report_branches = {}
    for branch in ('84p', '84n'):
        images = columns[branch]
        assert len(images) == 32 and labels[branch] == list(range(32))
        rank, rows, independent = sextic.rank_with_pivots(images, 65521)
        second, _, _ = sextic.rank_with_pivots(images, 65537)
        assert rank == second == (11 if branch == '84p' else 30)
        matrix = [[images[j].get(key, (0, 0))[component] for j in independent]
                  for key, component in rows]
        directions = []
        for dependent in range(32):
            if dependent in independent:
                continue
            rhs = [images[dependent].get(key, (0, 0))[component]
                   for key, component in rows]
            solution = exact.solve(matrix, rhs)
            coefficients = {dependent: Fraction(1)}
            coefficients.update({j: -value for j, value in zip(independent, solution)
                                 if value})
            direction = primitive(coefficients)
            assert exact_zero(images, direction)
            directions.append({'dependent_copy': dependent,
                               'terms': [[labels[branch][j], value]
                                         for j, value in sorted(direction.items())]})
        report_branches[branch] = {'channels': len(images), 'rank_65521': rank,
                                   'rank_65537': second,
                                   'selected_nullity': len(directions),
                                   'directions': directions}
        print(branch, 'rank', rank, 'nullity', len(directions), flush=True)
    report = {
        'schema': 'coupled-vector-320-t4-s1-grade3-k4-84-kernel-v1',
        'passed': True,
        'branches': report_branches,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'Exact zero on the 26,792 original nonzero selected grade-three rows only. Full grade-three nullity, grade-four images, other k4 channels and k5 remain separate.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT),
                      'nullities': {key: value['selected_nullity']
                                    for key, value in report_branches.items()}}), flush=True)


if __name__ == '__main__':
    main()
