#!/usr/bin/env python3
"""Necessary old theta8 image rank on the s^1 third-defect support."""

import gzip
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta6_image as sextic

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
DEFECT = BASE/'coupled_vector_320_transverse_third_s1_defect_sparse_v1.json.gz'
INVENTORY = BASE/'coupled_vector_320_transverse_third_s12_reduced_inventory_v1.json'
OUT = BASE/'coupled_vector_320_transverse_third_s1_old_rank_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    inventory = json.loads(INVENTORY.read_text())
    assert inventory['passed'] and inventory['results']['s^1'][
        'operator_eligible_source_channels'] == 111
    receipts = sorted(BASE.glob('coupled_transverse_third_s1_selected_k*.json'))
    assert len(receipts) == 33
    labels = []
    columns = []
    bindings = [DEFECT, INVENTORY, Path(__file__)]
    for path in receipts:
        receipt = json.loads(path.read_text())
        assert receipt['passed']
        binary = ROOT/receipt['payload']
        assert sha(binary) == receipt['payload_sha256']
        with gzip.open(binary, 'rt') as handle:
            rows = json.load(handle)['columns']
        for item in rows:
            labels.append((item['k'], item['branch'], item['copy']))
            columns.append({(a, alpha, mask): (re, im)
                            for a, alpha, mask, re, im in item['rows']})
        bindings.extend((path, binary))
    assert len(columns) == 111 and len(set(labels)) == 111
    with gzip.open(DEFECT, 'rt') as handle:
        rows = json.load(handle)['rows']
    defect = {(a, alpha, mask): (re, im)
              for a, alpha, mask, re, im in rows}
    assert len(defect) == 98858
    results = {}
    for grade in ('all', 1, 2, 3, 4):
        if grade == 'all':
            cols, rhs = columns, defect
        else:
            cols = [{key: value for key, value in column.items()
                     if (key[2] & 0xffff).bit_count() == grade}
                    for column in columns]
            rhs = {key: value for key, value in defect.items()
                   if (key[2] & 0xffff).bit_count() == grade}
        row = {}
        for prime in (65521, 65537):
            rank = sextic.rank_with_pivots(cols, prime)[0]
            joined = sextic.rank_with_pivots(cols+[rhs], prime)[0]
            row[str(prime)] = {'old_rank': rank,
                               'with_s1_defect_rank': joined,
                               'new_direction': joined-rank}
        results[str(grade)] = row
        print('grade', grade, row, flush=True)
    report = {
        'schema': 'direct-splitting-coupled-vector-320-transverse-third-s1-old-rank-v1',
        'passed': True,
        'old_source_columns': len(columns),
        'source_labels': [list(x) for x in labels],
        'selected_defect_keys': len(defect),
        'two_prime_results': results,
        'bindings': {str(p.relative_to(ROOT)): sha(p) for p in bindings},
        'boundary': ('Necessary two-prime selected-row screen for the 111 '
                     'operator-eligible old theta8 channels. A zero rank '
                     'increment requires exact solve and full replay; a '
                     'nonzero increment excludes only the fixed lower-order '
                     'choice within this old correction class, not vector '
                     'corrections or alternative representatives.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT)}))


if __name__ == '__main__':
    main()
