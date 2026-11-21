#!/usr/bin/env python3
"""Exact row obstruction to an old theta8 s2 third correction on selected keys."""
import gzip, hashlib, json, math, sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta6_image as sextic

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
DEFECT = BASE/'coupled_vector_320_transverse_third_s2_defect_sparse_v1.json.gz'
OUT = BASE/'coupled_vector_320_transverse_third_s2_exact_row_obstruction_v1.json'

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def subtract(target, source, factor):
    for key, value in source.items():
        new = target.get(key, Fraction(0)) - factor*value
        if new: target[key] = new
        else: target.pop(key, None)

def main():
    assert not OUT.exists()
    labels, columns, bindings = [], [], [DEFECT, Path(__file__)]
    paths = sorted(BASE.glob('coupled_transverse_third_s2_selected_k*.json'))
    assert len(paths) == 31
    for path in paths:
        receipt = json.loads(path.read_text())
        assert receipt['passed']
        binary = ROOT/receipt['payload']
        assert sha(binary) == receipt['payload_sha256']
        with gzip.open(binary, 'rt') as handle:
            items = json.load(handle)['columns']
        for item in items:
            labels.append((item['k'], item['branch'], item['copy']))
            columns.append({(a, alpha, mask): (re, im)
                            for a, alpha, mask, re, im in item['rows']})
        bindings.extend((path, binary))
    assert len(columns) == len(set(labels)) == 104
    with gzip.open(DEFECT, 'rt') as handle:
        rows = json.load(handle)['rows']
    defect = {(a, alpha, mask): (re, im)
              for a, alpha, mask, re, im in rows}
    assert len(defect) == 98128
    sample = set(sorted(defect)[::64])
    sampled_columns = [{key: pair for key, pair in col.items() if key in sample}
                       for col in columns]
    sampled_defect = {key: pair for key, pair in defect.items() if key in sample}
    ranks = {}
    for prime in (65521, 65537):
        a = sextic.rank_with_pivots(sampled_columns, prime)[0]
        b = sextic.rank_with_pivots(sampled_columns+[sampled_defect], prime)[0]
        ranks[str(prime)] = [a, b]
    assert all(pair == [65, 66] for pair in ranks.values())
    augmented_rank, pivot_rows, selected = sextic.rank_with_pivots(
        sampled_columns+[sampled_defect], 65521)
    assert augmented_rank == len(pivot_rows) == 66
    assert selected[-1] == 104
    basis = {}
    relations = []
    for i, (key, component) in enumerate(pivot_rows):
        vector = {j: Fraction(pair[component])
                  for j, col in enumerate(columns)
                  if (pair := col.get(key, (0, 0)))[component]}
        combo = {i: Fraction(1)}
        while vector:
            pivot = min(vector)
            old = basis.get(pivot)
            if old is None:
                factor = vector[pivot]
                basis[pivot] = ({j: value/factor for j, value in vector.items()},
                                {j: value/factor for j, value in combo.items()})
                break
            factor = vector[pivot]
            subtract(vector, old[0], factor)
            subtract(combo, old[1], factor)
        if not vector:
            relations.append(combo)
    assert len(basis) == 65 and len(relations) == 1
    relation = relations[0]
    denominator = math.lcm(*(value.denominator for value in relation.values()))
    integer = {i: int(value*denominator) for i, value in relation.items()}
    common = math.gcd(*integer.values())
    integer = {i: value//common for i, value in integer.items()}
    if integer[min(integer)] < 0:
        integer = {i: -value for i, value in integer.items()}
    source_responses = []
    for col in columns:
        source_responses.append(sum(weight*col.get(pivot_rows[i][0], (0, 0))[pivot_rows[i][1]]
                                    for i, weight in integer.items()))
    assert all(value == 0 for value in source_responses)
    response = sum(weight*defect.get(pivot_rows[i][0], (0, 0))[pivot_rows[i][1]]
                   for i, weight in integer.items())
    assert response != 0
    report = {
        'schema': 'direct-splitting-coupled-vector-320-transverse-third-s2-exact-row-obstruction-v1',
        'passed': True,
        'selected_sample_keys': len(sample),
        'two_prime_sample_ranks': ranks,
        'old_source_columns_annihilated_exactly': len(columns),
        'primitive_integer_row_relation_terms': [
            {'target': [*pivot_rows[i][0], pivot_rows[i][1]], 'coefficient': weight}
            for i, weight in sorted(integer.items())],
        'maximum_absolute_relation_coefficient': max(abs(x) for x in integer.values()),
        'defect_response': response,
        'bindings': {str(p.relative_to(ROOT)): sha(p) for p in bindings},
        'boundary': 'Exact exclusion of this fixed s2 third defect from the 104 operator-eligible old four-form theta8 image on the stated selected coordinates. It does not exclude vector theta8 corrections, earlier correction freedom, changed parents, or the complete coupled-parent lift.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'terms': len(integer),
                      'response': response, 'maxcoefficient': report['maximum_absolute_relation_coefficient']}))

if __name__ == '__main__':
    main()
