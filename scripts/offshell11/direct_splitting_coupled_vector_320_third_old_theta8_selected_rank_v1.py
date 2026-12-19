#!/usr/bin/env python3
"""Whole old four-form theta8 necessary rank on the fixed third-defect support."""

import glob
import gzip
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta6_image as sextic

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
K01 = BASE/'coupled_third_old_theta8_k0k1_selected_image_v1.json'
DEFECT = BASE/'coupled_vector_320_theta2_third_selected_defect_sparse_v1.json.gz'
OUT = BASE/'coupled_vector_320_theta2_third_old_theta8_selected_rank_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    receipts = [K01]+[Path(p) for p in glob.glob(str(BASE/'coupled_third_selected_*_v1.json'))]
    assert len(receipts) >= 15
    source = {}
    duplicates = 0
    bindings = [DEFECT, Path(__file__)]
    for receipt_path in sorted(receipts):
        receipt = json.loads(receipt_path.read_text())
        assert receipt['passed']
        binary = ROOT/receipt['payload']
        assert sha(binary) == receipt['payload_sha256']
        bindings.extend((receipt_path, binary))
        with gzip.open(binary, 'rt') as handle:
            records = json.load(handle)['columns']
        for item in records:
            label = (item['k'], item['branch'], item['copy'])
            column = {(a, alpha, mask): (re, im)
                      for a, alpha, mask, re, im in item['rows']}
            if label in source:
                assert source[label] == column, label
                duplicates += 1
            else:
                source[label] = column
    assert len(source) == 107, len(source)
    labels = sorted(source)
    columns = [source[label] for label in labels]
    with gzip.open(DEFECT, 'rt') as handle:
        records = json.load(handle)['rows']
    defect = {(a, alpha, mask): (re, im)
              for a, alpha, mask, re, im in records}
    assert len(defect) == 13455
    results = {}
    for grade in ('all', 0, 1, 2):
        if grade == 'all':
            old_columns, rhs = columns, defect
        else:
            old_columns = [{key: pair for key, pair in column.items()
                            if (key[2] & 0xffff).bit_count() == grade}
                           for column in columns]
            rhs = {key: pair for key, pair in defect.items()
                   if (key[2] & 0xffff).bit_count() == grade}
        row = {}
        for prime in (65521, 65537):
            rank = sextic.rank_with_pivots(old_columns, prime)[0]
            augmented = sextic.rank_with_pivots(old_columns+[rhs], prime)[0]
            row[str(prime)] = {'old_rank': rank,
                               'with_fixed_defect_rank': augmented,
                               'new_direction': augmented-rank}
        results[str(grade)] = row
        print('grade', grade, row, flush=True)
    report = {
        'schema': 'direct-splitting-coupled-vector-320-theta2-third-old-theta8-selected-rank-v1',
        'passed': True,
        'old_fourform_source_columns': len(columns),
        'duplicate_column_replays_equal': duplicates,
        'source_labels': [list(x) for x in labels],
        'fixed_defect_selected_keys': len(defect),
        'two_prime_results': results,
        'bindings': {str(p.relative_to(ROOT)): sha(p) for p in bindings},
        'boundary': ('All old four-form theta8 source channels at radical '
                     'grades zero through three, screened on the support '
                     'of one fixed selected third defect. Vector theta8 '
                     'channels, off-support target rows and earlier '
                     'correction freedom are not included. A rank change '
                     'does not prove a coupled-parent no-go.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'columns': len(columns), 'duplicates': duplicates}))


if __name__ == '__main__':
    main()
