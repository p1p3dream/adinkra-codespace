#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
python3 - <<'PY' | xargs -0 -P 3 -n 1 bash -lc
import json
import shlex
from pathlib import Path

base = Path('results/direct_splitting_fourform330_d1_20261031')
script = 'scripts/offshell11/direct_splitting_coupled_vector_320_t4_s1_k4_old_targeted4_image_v1.py'
for branch, total in (('36', 24), ('126', 30)):
    covered = set()
    for receipt in sorted(base.glob(f'coupled_vector_320_t4_s1_old_transport_k4_{branch}_*_v1.json')):
        data = json.loads(receipt.read_text())
        assert data['passed'] and data['external_type'] == branch
        for copy in data['copies']:
            assert copy not in covered
            covered.add(copy)
            out = base/f'coupled_vector_320_t4_s1_k4_old_{branch}_copy{copy}_targeted4_v1.json'
            if out.exists():
                assert json.loads(out.read_text())['passed']
                continue
            command = 'python3 '+shlex.join([script, str(receipt), branch, str(copy)])
            print(command, end='\0')
    assert covered == set(range(total)), (branch, sorted(covered))
PY
python3 - <<'PY'
import json
from pathlib import Path
base = Path('results/direct_splitting_fourform330_d1_20261031')
for branch, total in (('36', 24), ('126', 30)):
    for copy in range(total):
        receipt = base/f'coupled_vector_320_t4_s1_k4_old_{branch}_copy{copy}_targeted4_v1.json'
        assert json.loads(receipt.read_text())['passed'], receipt
print('sealed all 54 k4 36/126 targeted grade-four columns')
PY
