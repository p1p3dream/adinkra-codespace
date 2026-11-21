#!/usr/bin/env python3
"""Second selected grade-two null direction changing the second grade-three dual."""

import gzip
import hashlib
import json
import math
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_theta2_first_lift_witness_v1 as exact
import direct_splitting_fourform330_d1_320_theta6_image as sextic

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
STEMS = ('36_0_15', '126_0_5', '126_5_10')
OUT = BASE/'coupled_vector_320_t4_s1_grade2_k3_dual_escape2_v1.json'
SECOND_DUAL = BASE/'coupled_vector_320_t4_s1_grade3_old84_escape_dual_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path, bindings):
    receipt = json.loads(path.read_text())
    assert receipt['passed']
    bindings.append(path)
    payload = ROOT/receipt['payload']
    assert sha(payload) == receipt['payload_sha256']
    bindings.append(payload)
    with gzip.open(payload, 'rt') as handle:
        return json.load(handle)


def main():
    assert not OUT.exists()
    second_dual = json.loads(SECOND_DUAL.read_text())
    assert second_dual['passed'] and second_dual['exact_zero_k3_escape_response']
    bindings = [SECOND_DUAL, Path(__file__), Path(exact.__file__),
                Path(sextic.__file__)]
    labels, columns, duals = [], [], []
    for stem in STEMS:
        image_path = BASE/f'coupled_vector_320_t4_s1_grade2_old_k3_{stem}_probe_v1.json'
        dual_path = BASE/f'coupled_vector_320_t4_s1_grade3_old_k3_{stem}_escape_dual_v1.json'
        image = load(image_path, bindings)['columns']
        dual_receipt = json.loads(dual_path.read_text())
        assert dual_receipt['passed']
        bindings.append(dual_path)
        responses = {(item['branch'], item['copy']): item['response']
                     for item in dual_receipt['responses']}
        for item in image:
            label = (item['k'], item['branch'], item['copy'])
            labels.append(label)
            columns.append({(a, alpha, mask): (re, im)
                            for a, alpha, mask, re, im in item['rows']})
            duals.append(responses[label[1:]])
    assert len(columns) == 25
    ranks = {}
    for prime in (65521, 65537):
        rank, pivots, independent = sextic.rank_with_pivots(columns, prime)
        augmented = [dict(column, **{}) for column in columns]
        for column, value in zip(augmented, duals):
            column[(999, 999, 999)] = (value, 0)
        joint_rank, _, _ = sextic.rank_with_pivots(augmented, prime)
        assert (rank, joint_rank) == (23, 24)
        ranks[str(prime)] = {'grade2_probe': rank, 'with_grade3_dual': joint_rank}
        if prime == 65521:
            chosen_rows, chosen_cols = pivots, independent
    matrix = [[columns[j].get(key, (0, 0))[component] for j in chosen_cols]
              for key, component in chosen_rows]
    escape = None
    for dependent in range(len(columns)):
        if dependent in chosen_cols:
            continue
        rhs = [columns[dependent].get(key, (0, 0))[component]
               for key, component in chosen_rows]
        coefficients = exact.solve(matrix, rhs)
        residual = defaultdict(Fraction)
        for j, value in zip(chosen_cols, coefficients):
            if value:
                for key, pair in columns[j].items():
                    for component, entry in enumerate(pair):
                        residual[key, component] -= value*entry
        for key, pair in columns[dependent].items():
            for component, entry in enumerate(pair):
                residual[key, component] += entry
        assert not any(residual.values())
        response = Fraction(duals[dependent])-sum(
            value*duals[j] for j, value in zip(chosen_cols, coefficients))
        if response:
            terms = [(dependent, Fraction(1))]+[(j, -value)
                      for j, value in zip(chosen_cols, coefficients) if value]
            scale = math.lcm(*(value.denominator for _, value in terms))
            integer = [(j, int(value*scale)) for j, value in terms]
            divisor = math.gcd(*(value for _, value in integer))
            integer = [(j, value//divisor) for j, value in integer]
            escape = (integer, int(response*scale)//divisor)
            break
    assert escape is not None and escape[1] != 0
    terms, response = escape
    report = {
        'schema': 'coupled-vector-320-t4-s1-grade2-k3-dual-escape2-v1',
        'passed': True,
        'source_columns': len(columns),
        'ranks': ranks,
        'solution_terms': [{'channel': labels[j], 'coefficient': value}
                           for j, value in terms],
        'selected_grade2_probe_image_zero': True,
        'grade3_dual_response': response,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'Second exact null direction only on the nonzero 1/256 grade-two probe rows. Full grade-two preservation and full grade-three repair have not been shown.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'terms': len(terms), 'dual_response': response}), flush=True)


if __name__ == '__main__':
    main()
