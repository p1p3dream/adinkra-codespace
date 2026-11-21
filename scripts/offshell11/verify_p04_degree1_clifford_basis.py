#!/usr/bin/env python3
"""Independent full-matrix check of all sampled Clifford-basis minors."""
from pathlib import Path
import hashlib
import json

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'docs/11d-offshell-work/P04/charge-channels-20261030'
MANIFEST = json.loads((BASE / 'clifford-intertwiner-basis.json').read_text())
LAYOUT = json.loads((ROOT / 'docs/11d-offshell-work/P00/legacy-layouts.json').read_text())['formats']['H1760MJ1']
PRIME = 65521


def determinant(matrix):
    a = [[x % PRIME for x in row] for row in matrix]
    result = 1
    for col in range(len(a)):
        pivot = next((row for row in range(col, len(a)) if a[row][col]), None)
        assert pivot is not None
        if pivot != col:
            a[col], a[pivot] = a[pivot], a[col]
            result = -result
        value = a[col][col]
        result = result * value % PRIME
        inverse = pow(value, PRIME - 2, PRIME)
        for row in range(col + 1, len(a)):
            factor = a[row][col] * inverse % PRIME
            a[row] = [(x - factor * y) % PRIME for x, y in zip(a[row], a[col])]
    return result % PRIME


def main():
    path = ROOT / LAYOUT['path']
    raw = path.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == LAYOUT['sha256'] == MANIFEST['input_sha256']
    offset = 8 + 2 * 1024 * 8
    gamma = [np.frombuffer(raw[offset + i * 1024:offset + (i + 1) * 1024],
                           dtype=np.int8).astype(np.int64).reshape(32, 32)
             for i in range(11)]
    identity = np.eye(32, dtype=np.int64)
    checked_rows = 0
    for group in MANIFEST['results']:
        rows = []
        for witness in group['minor_rows']:
            form = identity.copy()
            for axis in witness['form_axes']:
                form = form @ gamma[axis]
            factors = [form, gamma[witness['momentum_axis']],
                       gamma[witness['output_vector_axis']], gamma[witness['input_vector_axis']]]
            values = []
            for order in MANIFEST['candidate_orders']:
                matrix = identity.copy()
                for factor in order:
                    matrix = matrix @ factors[factor]
                values.append(int(matrix[witness['spinor_output'], witness['spinor_input']]))
            assert values == witness['evaluation']
            rows.append(values)
            checked_rows += 1
        columns = group['selected_product_order_indices']
        assert [MANIFEST['candidate_orders'][i] for i in columns] == group['selected_product_orders']
        minor = [[row[c] for c in columns] for row in rows]
        assert determinant(minor) == group['minor_determinant_mod_65521'] != 0
        assert len(rows) == group['character_upper_bound']
    receipt = {'schema': 'offshell11-p04-clifford-basis-independent-validation-v1',
               'source_sha256': LAYOUT['sha256'],
               'manifest_sha256': hashlib.sha256((BASE / 'clifford-intertwiner-basis.json').read_bytes()).hexdigest(),
               'full_matrix_evaluation_rows': checked_rows,
               'independent_minor_determinants_match': True,
               'selected_maps': sum(len(group['selected_product_order_indices']) for group in MANIFEST['results']),
               'scope': 'sampled 37-map lower-bound witnesses; character upper bounds are checked separately'}
    (BASE / 'clifford-basis-validation.json').write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(json.dumps(receipt, sort_keys=True))


if __name__ == '__main__':
    main()
