#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
export OPENBLAS_NUM_THREADS=1

base=results/direct_splitting_fourform330_d1_20261031
groups=('0 3' '3 8' '8 12' '12 16' '16 20' '20 24' '24 28' '28 32')
for group in "${groups[@]}"; do
  read -r start stop <<< "$group"
  transport="$base/coupled_vector_320_t4_s1_old_transport_k4_84_${start}_${stop}_v1.json"
  for branch in 84p 84n; do
    for ((copy=start; copy<stop; copy++)); do
      receipt="$base/coupled_vector_320_t4_s1_k4_old_${branch}_copy${copy}_targeted4_v1.json"
      if [[ ! -f "$receipt" ]]; then
        printf '%s %s %s\n' "$transport" "$branch" "$copy"
      fi
    done
  done
done | xargs -r -P3 -n3 bash -c 'python3 -u scripts/offshell11/direct_splitting_coupled_vector_320_t4_s1_k4_old_targeted4_image_v1.py "$0" "$1" "$2"'

python3 - <<'PY'
import hashlib, json
from pathlib import Path
base = Path('results/direct_splitting_fourform330_d1_20261031')
for branch in ('84p', '84n'):
    for copy in range(32):
        path = base/f'coupled_vector_320_t4_s1_k4_old_{branch}_copy{copy}_targeted4_v1.json'
        receipt = json.loads(path.read_text())
        assert receipt['passed'] and receipt['branch'] == branch and receipt['copy'] == copy
        payload = Path(receipt['payload'])
        assert hashlib.sha256(payload.read_bytes()).hexdigest() == receipt['payload_sha256']
print('all 64 old k4 84 targeted columns sealed', flush=True)
PY
