#!/usr/bin/env bash
set -euo pipefail
source="$HOME/adynkra-runs/physical-fk-b5-10001.Dwyg7R/exact-export"
sha256sum "$source/tables.bin" "$source"/exact-source-column-{01,02,15,16,17,18}.bin full-{space,null}.txt *.cu > inputs.sha256
for p in 1073741783 1073741723 1073741719; do
  /usr/local/cuda/bin/nvcc -std=c++17 -O3 -arch=sm_89 --expt-relaxed-constexpr \
    -Xcompiler=-pthread -DFK_G4_LITERAL_OUTPUT -DFK_G4_POLYNOMIAL_PRIME=$p \
    fk_ordinary_g4_polynomial_leading.cu -o "replay-$p" > "build-$p.log" 2>&1 &
  echo $! >> builds.pid
done
rc=0
while read -r pid; do wait "$pid" || rc=$?; done < builds.pid
test "$rc" -eq 0
python3 - <<'PY'
from pathlib import Path
p=Path('full-space.txt').read_text().splitlines()
r=p[0].split(); assert r[:3]==['0','131072','5184']
r[2]='-5184'
p[0]=' '.join(r)
Path('mutation.txt').write_text('\n'.join(p)+'\n')
PY
for p in 1073741783 1073741723 1073741719; do
  ./replay-$p "$source/tables.bin" "$source" full-null.txt . full-space.txt x-only > "normal-$p.jsonl"
done
./replay-1073741783 "$source/tables.bin" "$source" full-null.txt . mutation.txt x-only > mutation.jsonl
date -u +%FT%TZ >finished_utc
