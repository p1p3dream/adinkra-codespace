#!/usr/bin/env python3
"""Compact old-only exclusion on selected grade-three/four/five rows."""
import gzip
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta6_image as sextic

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
G4 = BASE/'coupled_vector_320_transverse_third_s1_grade4_old_spill_screen_v1.json'
G5 = BASE/'coupled_vector_320_transverse_third_s1_grade5_old_spill_screen_v1.json'
OUT = BASE/'coupled_vector_320_transverse_third_s1_grade345_old_joint_nogo_v1.json'

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def read(path):
    receipt = json.loads(path.read_text())
    assert receipt['passed']
    binary = ROOT/receipt['payload']
    assert sha(binary) == receipt['payload_sha256']
    with gzip.open(binary, 'rt') as handle:
        payload = json.load(handle)
    return payload, binary

def column(rows):
    return {(a, alpha, mask): (re, im)
            for a, alpha, mask, re, im in rows}

def load_joint():
    grade4, binary4 = read(G4)
    grade5, binary5 = read(G5)
    columns = {tuple(label): column(rows)
               for label, rows in zip(grade4['labels'], grade4['columns'])}
    assert len(columns) == 61
    for label, rows in zip(grade5['labels'], grade5['columns']):
        key = tuple(label)
        if key[0] != 5:
            continue
        other = column(rows)
        assert not (columns[key].keys() & other.keys())
        columns[key].update(other)
    bindings = [G4, binary4, G5, binary5, Path(__file__)]
    count3 = 0
    for path in BASE.glob('coupled_transverse_third_s1_selected_k4_*.json'):
        receipt = json.loads(path.read_text())
        assert receipt['passed']
        binary = ROOT/receipt['payload']
        assert sha(binary) == receipt['payload_sha256']
        with gzip.open(binary, 'rt') as handle:
            items = json.load(handle)['columns']
        for item in items:
            key = item['k'], item['branch'], item['copy']
            other = column(row for row in item['rows']
                           if (row[2]&65535).bit_count() == 3)
            assert not (columns[key].keys() & other.keys())
            columns[key].update(other)
            count3 += 1
        bindings.extend((path, binary))
    assert count3 == 34
    labels = sorted(columns)
    vectors = [columns[label] for label in labels]
    rhs = column(grade4['rhs'])
    return labels, vectors, rhs, bindings, {
        'grade3_old_channels': count3,
        'grade4_spill_sample_rows': len(grade4['rhs']),
        'grade5_spill_sample_rows': len(grade5['rhs']),
    }

def determinant_mod(matrix, prime):
    a = [[x%prime for x in row] for row in matrix]
    result = 1
    for j in range(len(a)):
        pivot = next((i for i in range(j, len(a)) if a[i][j]), None)
        if pivot is None:
            return 0
        if pivot != j:
            a[j], a[pivot] = a[pivot], a[j]
            result = -result
        value = a[j][j]
        result = result*value%prime
        inverse = pow(value, -1, prime)
        for i in range(j+1, len(a)):
            factor = a[i][j]*inverse%prime
            if factor:
                for k in range(j, len(a)):
                    a[i][k] = (a[i][k]-factor*a[j][k])%prime
    return result%prime

def main():
    assert not OUT.exists()
    labels, columns, rhs, bindings, counts = load_joint()
    assert len(columns) == 61
    ranks = {}
    for prime in (65521, 65537):
        a = sextic.rank_with_pivots(columns, prime)[0]
        b = sextic.rank_with_pivots(columns+[rhs], prime)[0]
        ranks[str(prime)] = [a, b]
    assert all(pair == [61, 62] for pair in ranks.values())
    rank, pivots, chosen = sextic.rank_with_pivots(columns+[rhs], 65521)
    assert rank == 62 and chosen[-1] == 61
    minor = [[(columns+[rhs])[j].get(key, (0, 0))[component]
              for j in chosen] for key, component in pivots]
    determinant = determinant_mod(minor, 65521)
    assert determinant
    report = {'schema': 'coupled-vector-320-s1-grade345-old-joint-nogo-v1',
              'passed': True, 'old_source_columns': len(columns),
              'source_labels': [list(x) for x in labels],
              'two_prime_image_augmented_ranks': ranks,
              'compact_nonzero_minor': {
                  'target_rows': [[*key, component] for key, component in pivots],
                  'source_columns': chosen,
                  'determinant_mod_65521': determinant},
              **counts,
              'bindings': {str(p.relative_to(ROOT)): sha(p) for p in bindings},
              'boundary': 'Exact nonmembership of this fixed grade-four residual in all 61 old k4/k5 channels while preserving stated selected grade-three/five rows. Vector corrections, different representatives, and full coupled irreducibility remain open.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'ranks': ranks, 'determinant': determinant}), flush=True)

if __name__ == '__main__':
    main()
