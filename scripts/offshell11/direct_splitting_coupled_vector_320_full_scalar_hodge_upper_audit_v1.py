#!/usr/bin/env python3
"""Independently compare upper scalar bands with exact Hodge transport."""

import collections
import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
INDEX = BASE / 'coupled_vector_320_full_scalar_band_index_v1.json'
HODGE = BASE / 'coupled_vector_320_hodge_upper_scalar_bands_v1.json'
FULL = BASE / 'coupled_vector_320_normalized_scalar_full_v1.json'
OUT = BASE / 'coupled_vector_320_full_scalar_hodge_upper_audit_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def diagonal_equivalence(old, new):
    assert set(old) == set(new)
    edges = collections.defaultdict(list)
    for (row, col), value in old.items():
        ratio = new[row, col] / value
        edges['r', row].append((('c', col), ratio))
        edges['c', col].append((('r', row), ratio))
    scales = {}
    components = 0
    for node in edges:
        if node in scales:
            continue
        components += 1
        scales[node] = Fraction(1)
        queue = collections.deque([node])
        while queue:
            here = queue.popleft()
            for there, ratio in edges[here]:
                expected = ratio / scales[here]
                if there in scales:
                    if scales[there] != expected:
                        return False, components
                else:
                    scales[there] = expected
                    queue.append(there)
    return True, components


def rank_mod(entries, rows, cols, prime=65537):
    matrix = [[0]*cols for _ in range(rows)]
    for (row, col), value in entries.items():
        matrix[row][col] = value.numerator * pow(value.denominator, -1, prime) % prime
    rank = 0
    for col in range(cols):
        pivot = next((r for r in range(rank, rows) if matrix[r][col]), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        inv = pow(matrix[rank][col], -1, prime)
        for row in range(rank+1, rows):
            if matrix[row][col]:
                factor = matrix[row][col]*inv % prime
                for j in range(col, cols):
                    matrix[row][j] = (matrix[row][j] - factor*matrix[rank][j]) % prime
        rank += 1
    return rank


def main():
    index = json.loads(INDEX.read_text())['by_radical_degree']
    hodge = json.loads(HODGE.read_text())
    full = json.loads(FULL.read_text())
    assert hodge['passed'] and full['passed']
    checks = []
    mutation_detected = False
    for band in hodge['bands']:
        source_degree, target_degree = band['source_degree'], band['target_degree']
        source_start = index[source_degree]['source_column_start']
        target_start = index[target_degree]['target_row_start']
        rows, cols = band['shape']
        old = {(r-target_start,c-source_start): Fraction(num,den)
               for r,c,num,den in band['entries']}
        new = {(r-target_start,c-source_start): Fraction(rn,rd)
               for r,c,degree,rn,rd,inn,ind in full['entries']
               if source_start <= c < source_start+cols
               and target_start <= r < target_start+rows
               and degree == int(band['kind']=='contraction')
               and rn}
        assert set(old) == set(new)
        assert all(value for value in old.values())
        equivalent, components = diagonal_equivalence(old,new)
        assert equivalent
        old_rank = rank_mod(old,rows,cols)
        new_rank = rank_mod(new,rows,cols)
        assert old_rank == new_rank
        if not mutation_detected:
            for key in old:
                changed = dict(new)
                changed[key] += 1
                if not diagonal_equivalence(old,changed)[0]:
                    mutation_detected = True
                    break
        checks.append({'kind':band['kind'],
                       'source_degree':source_degree,
                       'target_degree':target_degree,
                       'shape':[rows,cols],
                       'matched_nonzero_entries':len(old),
                       'modular_rank':old_rank,
                       'diagonal_equivalence_components':components})
    assert len(checks) == 9 and mutation_detected
    report = {
        'schema':'coupled-vector-320-full-scalar-hodge-upper-audit-v1',
        'passed':True,
        'bands_checked':len(checks),
        'total_matched_nonzero_entries':sum(x['matched_nonzero_entries'] for x in checks),
        'all_exact_diagonal_equivalences':True,
        'one_entry_mutation_detected':mutation_detected,
        'checks':checks,
        'input_sha256':{str(p.relative_to(ROOT)):sha(p)
                        for p in (INDEX,HODGE,FULL,Path(__file__))},
        'boundary':'Independent Hodge-basis cross-check of nine upper scalar offdiagonal bands. Diagonal equivalence accounts for primitive versus unit-highest source and target normalizations. This does not independently reconstruct the entire 496x393 operator or prove irreducibility.'
    }
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),
                      'bands':len(checks),
                      'matched_entries':report['total_matched_nonzero_entries']}))


if __name__ == '__main__':
    main()
