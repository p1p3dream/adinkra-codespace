#!/usr/bin/env python3
"""Screen the coupled second defect against archived strict theta6 columns."""

import gzip
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta6_image as sextic

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
OLD = BASE / 'theta6_image.json'
DEFECT = BASE / 'coupled_vector_320_theta2_second_defect_v1.json'
DEFECT_PAYLOAD = BASE / 'coupled_vector_320_theta2_second_defect_sparse_v1.json.gz'
OUT = BASE / 'coupled_vector_320_theta2_second_old_image_screen_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    old = json.loads(OLD.read_text())
    defect_receipt = json.loads(DEFECT.read_text())
    assert old['passed'] and defect_receipt['passed']
    with gzip.open(sextic.SELECTED_PAYLOAD, 'rt') as handle:
        data = json.load(handle)
    old_columns = [{(a, alpha, mask): (re, im)
                    for a, alpha, mask, re, im in rows}
                   for rows in data['columns']]
    assert len(old_columns) == 105
    with gzip.open(DEFECT_PAYLOAD, 'rt') as handle:
        defect_data = json.load(handle)
    defect = {(a, alpha, mask): (re, im)
              for a, alpha, mask, re, im in defect_data['rows']
              if sextic.selected(a, alpha, mask)}
    assert len(defect) == defect_receipt['selected_mod32_support']
    results = {}
    for prime in (65521, 65537):
        old_rank = sextic.rank_with_pivots(old_columns, prime)[0]
        augmented_rank = sextic.rank_with_pivots(old_columns+[defect], prime)[0]
        assert old_rank == old['modular_ranks'][str(prime)]
        results[str(prime)] = {'old_rank': old_rank,
                               'with_fixed_defect_rank': augmented_rank,
                               'new_direction': augmented_rank-old_rank}
        print(prime, results[str(prime)], flush=True)
    report = {
        'schema': 'direct-splitting-coupled-vector-320-theta2-second-old-image-screen-v1',
        'passed': True,
        'old_fourform_theta6_columns': len(old_columns),
        'fixed_defect_selected_rows': len(defect),
        'two_prime_results': results,
        'bindings': {str(p.relative_to(ROOT)): sha(p)
                     for p in (OLD, sextic.SELECTED_PAYLOAD, DEFECT,
                               DEFECT_PAYLOAD, Path(__file__))},
        'boundary': ('A sampled necessary screen of one fixed first-lift '
                     'representative against old four-form theta6 correction '
                     'columns only. Vector theta6 corrections and the '
                     'five-dimensional first-lift solution freedom are '
                     'not included; rank growth is not a coupled-parent no-go.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT)}))


if __name__ == '__main__':
    main()
