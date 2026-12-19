#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
python3 - <<'PY' | xargs -0 -P 2 -n 1 bash -lc
import json
import shlex
from pathlib import Path

base = Path('results/direct_splitting_fourform330_d1_20261031')
script = 'scripts/offshell11/direct_splitting_coupled_vector_320_t4_s1_grade3_old_k4_probe_v1.py'
for branch in ('36', '126'):
    for receipt in sorted(base.glob(f'coupled_vector_320_t4_s1_old_transport_k4_{branch}_*_v1.json')):
        data = json.loads(receipt.read_text())
        assert data['passed'] and data['external_type'] == branch
        start, stop = data['copies'][0], data['copies'][-1]+1
        out = base/f'coupled_vector_320_t4_s1_grade3_old_k4_{branch}_{start}_{stop}_probe_v1.json'
        if out.exists():
            assert json.loads(out.read_text())['passed']
            continue
        print('python3 '+shlex.join([script, str(receipt)]), end='\0')
PY
python3 - <<'PY'
import gzip
import json
from pathlib import Path

base = Path('results/direct_splitting_fourform330_d1_20261031')
for branch, total in (('36', 24), ('126', 30)):
    seen = set()
    for path in base.glob(f'coupled_vector_320_t4_s1_grade3_old_k4_{branch}_*_probe_v1.json'):
        report = json.loads(path.read_text())
        assert report['passed']
        with gzip.open(report['payload'], 'rt') as handle:
            columns = json.load(handle)['columns']
        for col in columns:
            assert col['branch'] == branch and col['copy'] not in seen
            seen.add(col['copy'])
    assert seen == set(range(total)), (branch, sorted(seen))
print('sealed all 54 old k4 36/126 sampled grade-three images')
PY
