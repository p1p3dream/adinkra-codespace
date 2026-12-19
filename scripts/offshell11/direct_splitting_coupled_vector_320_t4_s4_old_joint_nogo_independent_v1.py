#!/usr/bin/env python3
"""Independent exact replay of the compact old-only fourth-order separator."""

import gzip
import hashlib
import json
import math
from collections import Counter, defaultdict
from functools import reduce
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
PROOF = BASE/'coupled_vector_320_t4_s4_old_joint_nogo_v1.json'
TERM_DEFECT = BASE/'coupled_vector_320_t4_s4_selected_defect_v1.json'
CHAR = BASE/'theta10_full_character_independent_audit.json'
OUT = BASE/'coupled_vector_320_t4_s4_old_joint_nogo_independent_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    proof = json.loads(PROOF.read_text())
    term = json.loads(TERM_DEFECT.read_text())
    character = json.loads(CHAR.read_text())
    assert all(item['passed'] for item in (proof, term, character))
    assert len(proof['exact_dual_rows']) == 29
    weights = {(a, alpha, mask, component): value
               for a, alpha, mask, component, value in proof['exact_dual_rows']}
    assert len(weights) == 29
    assert reduce(math.gcd, (abs(value) for value in weights.values())) == 1
    by_grade = Counter((mask & 0xffff).bit_count() for _, _, mask, _ in weights)
    assert by_grade == {7: 12, 8: 14, 9: 3}
    bindings = [PROOF, TERM_DEFECT, CHAR, Path(__file__)]
    responses = defaultdict(int)
    families = defaultdict(set)
    receipts = sorted(BASE.glob('coupled_vector_320_t4_s4_old_grade[789]_image_*.json'))
    assert len(receipts) == 19
    for receipt_path in receipts:
        receipt = json.loads(receipt_path.read_text())
        assert receipt['passed']
        payload_path = ROOT/receipt['payload']
        assert sha(payload_path) == receipt['payload_sha256']
        with gzip.open(payload_path, 'rt') as handle:
            columns = json.load(handle)['columns']
        for column in columns:
            channel = (column['k'], column['branch'], column['copy'])
            families[channel[0]].add(channel)
            for a, alpha, mask, re, im in column['rows']:
                responses[channel] += weights.get((a, alpha, mask, 0), 0)*re
                responses[channel] += weights.get((a, alpha, mask, 1), 0)*im
        bindings.extend((receipt_path, payload_path))
    expected = {7: 78, 8: 46, 9: 15, 10: 3}
    assert {k: len(v) for k, v in families.items()} == expected
    assert len(set().union(*families.values())) == 142
    assert all(value == 0 for value in responses.values())
    assert sum(character['theta10_source_by_radical_degree'][str(k)]['physical_total']
               for k in expected) == 142
    defect_payload = ROOT/term['payload']
    assert sha(defect_payload) == term['payload_sha256']
    with gzip.open(defect_payload, 'rt') as handle:
        defect_rows = json.load(handle)['rows']
    reading = 0
    for a, alpha, mask, re, im in defect_rows:
        reading += weights.get((a, alpha, mask, 0), 0)*re
        reading += weights.get((a, alpha, mask, 1), 0)*im
    assert reading == proof['exact_dual_nonzero_defect_response']
    assert reading != 0
    bindings.append(defect_payload)
    report = {'schema': 'coupled-vector-320-t4-s4-old-joint-nogo-independent-v1',
              'passed': True,
              'dual_rows': len(weights),
              'dual_rows_by_radical_grade': dict(sorted(by_grade.items())),
              'old_source_channels_by_grade': expected,
              'old_source_channels_checked': 142,
              'old_source_column_responses_all_zero': True,
              'independent_termwise_defect_response': reading,
              'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
              'boundary': 'Independent replay of an exact selected-row old-only obstruction for the fixed pure t4 s4 defect. Vector corrections and alternative cubic representatives remain untested; no universal or irreducibility claim follows.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'channels': 142, 'dual_rows': len(weights),
                      'defect_response': reading}))


if __name__ == '__main__':
    main()
