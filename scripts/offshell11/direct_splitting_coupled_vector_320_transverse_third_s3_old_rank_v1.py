#!/usr/bin/env python3
"""Two-prime necessary old theta8 image rank on the s^3 third defect sample."""

import glob
import gzip
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta6_image as sextic

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
DEFECT = BASE / 'coupled_vector_320_transverse_third_s3_defect_sparse_v1.json.gz'
SWAPS = [BASE / 'coupled_vector_320_transverse_theta8_k5_transport_swap_v1.json',
         BASE / 'coupled_vector_320_transverse_theta8_highgrade_transport_swap_v1.json']
OUT = BASE / 'coupled_vector_320_transverse_third_s3_old_rank_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    expected = []
    for path in SWAPS:
        swap = json.loads(path.read_text())
        assert swap['passed']
        for family in swap['families']:
            for item in family['lowering_receipts']:
                expected.append(BASE / ('coupled_transverse_third_s3_selected_'+
                                        Path(item['receipt']).stem+'.json'))
    assert len(expected) == 25 and len(set(expected)) == 25
    labels = []
    columns = []
    bindings = [DEFECT, *SWAPS, Path(__file__)]
    for path in expected:
        item = json.loads(path.read_text())
        assert item['passed']
        payload = ROOT / item['payload']
        assert sha(payload) == item['payload_sha256']
        with gzip.open(payload, 'rt') as handle:
            data = json.load(handle)['columns']
        for col in data:
            labels.append((col['k'], col['branch'], col['copy']))
            columns.append({(a, alpha, mask): (re, im)
                            for a, alpha, mask, re, im in col['rows']})
        bindings.extend((path, payload))
    assert len(columns) == 104 and len(set(labels)) == 104
    with gzip.open(DEFECT, 'rt') as handle:
        data = json.load(handle)
    defect = {(a, alpha, mask): (re, im)
              for a, alpha, mask, re, im in data['rows']}
    assert len(defect) == 12365
    results = {}
    for grade in ('all', 5, 6):
        if grade == 'all':
            cols, rhs = columns, defect
        else:
            cols = [{key: value for key, value in col.items()
                     if (key[2] & 0xffff).bit_count() == grade}
                    for col in columns]
            rhs = {key: value for key, value in defect.items()
                   if (key[2] & 0xffff).bit_count() == grade}
        result = {}
        for prime in (65521, 65537):
            rank = sextic.rank_with_pivots(cols, prime)[0]
            joined = sextic.rank_with_pivots(cols+[rhs], prime)[0]
            result[str(prime)] = {'old_rank': rank,
                                  'with_s3_defect_rank': joined,
                                  'new_direction': joined-rank}
        results[str(grade)] = result
        print('grade', grade, result, flush=True)
    report = {
        'schema': 'direct-splitting-coupled-vector-320-transverse-third-s3-old-rank-v1',
        'passed': True,
        'old_fourform_source_columns': len(columns),
        'source_labels': [list(x) for x in labels],
        'selected_defect_keys': len(defect),
        'two_prime_results': results,
        'bindings': {str(p.relative_to(ROOT)): sha(p) for p in bindings},
        'boundary': ('Necessary selected-row screen for all 104 old four-form '
                     'theta8 channels at radical grades five through seven. '
                     'A zero rank increment permits an exact selected solve '
                     'but does not prove a full third lift. A nonzero increment '
                     'does not rule out vector corrections or earlier freedom.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT)}))


if __name__ == '__main__':
    main()
