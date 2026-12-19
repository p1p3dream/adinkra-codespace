#!/usr/bin/env bash
# Transfer staged exact inputs, admit a bounded CUDA projection, and verify it locally.
set -euo pipefail
if [ "$#" -lt 4 ]; then
  echo "usage: $0 RESULT_ROOT REMOTE_PROJECTOR_ROOT SSH_HOST BAND..." >&2
  exit 2
fi
base=$1; remote=$2; host=$3
shift 3
tool_dir=$(cd "$(dirname "$0")" && pwd)
for band in "$@"; do
  [[ $band =~ ^(Einstein|Rarita)-H[0-9]+$ ]] || exit 2
  stage=$base/$band-stage
  out=$base/$band-GPU
  if [ -f "$out/verified.json" ]; then continue; fi
  deadline=$(( $(date +%s) + 3600 ))
  while [ ! -f "$out/plan.json" ]; do
    if [ "$(date +%s)" -ge "$deadline" ]; then echo "missing plan: $band" >&2; exit 3; fi
    sleep 5
  done
  need=$(python3 - "$out/plan.bin" <<'PY'
import struct,sys
with open(sys.argv[1],"rb") as f:
    assert f.read(8)==b"FKHWCS01"
    m,n,g,r=struct.unpack("<4I",f.read(16))
    assert m and n and 0<g<=1024 and r==16
    h=m; graph=0
    for _ in range(g):
        a,b,z=struct.unpack("<3I",f.read(12))
        size=(b+1)*4+6*z
        graph+=size
        h=max(h,a,b)
        f.seek(size,1)
print((4*m*n+8*h*n+graph+(1<<20)-1)//(1<<20)+1536)
PY
)
  r=$(ssh -o BatchMode=yes -o ConnectTimeout=8 "$host" "mktemp -d '$remote/$band.XXXXXXXX'")
  printf '%s\n' "$r" > "$out/remote-20261129.txt"
  printf '%s remote=%s minimum_free_MiB=%s\n' "$band" "$r" "$need"
  COPYFILE_DISABLE=1 tar -C "$out" -cf - input.bin plan.bin | ssh -o BatchMode=yes "$host" "tar -C '$r' -xf -"
  ssh -o BatchMode=yes "$host" "set -euo pipefail; cd '$r'; until [ \$(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits) -ge '$need' ]; do sleep 10; done; sha256sum input.bin plan.bin; sha256sum '$remote/gpu_spin9_highest257'; /usr/bin/time -f 'worker_wall_seconds=%e' '$remote/gpu_spin9_highest257' plan.bin input.bin projected.bin; sha256sum projected.bin" 2>&1 | tee "$out/gpu.log"
  ssh -o BatchMode=yes "$host" "cat '$r/projected.bin'" > "$out/projected.bin"
  python3 "$tool_dir/verify_frozen_opposite_pair_gpu_projector.py" "$stage" "$out"
done
