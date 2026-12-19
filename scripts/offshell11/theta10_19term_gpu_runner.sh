#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
BASE=results/direct_splitting_fourform330_d1_20261031
HOST=${HOST:-brandon@stonkbot}
REMOTE=/tmp/theta10_19term

python3 - <<'PY'
import hashlib,json
from pathlib import Path
x=json.loads(Path('results/direct_splitting_fourform330_d1_20261031/theta10_19term_gpu_preflight.json').read_text())
assert x['passed'] and x['gpu_hash_capacity']==2**25
for path,expected in x['bindings'].items():
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==expected,path
for row in x['grades'].values():
    assert row['absolute_sum_i64_bound']<2**63
    for receipt in row['group_receipts']:
        group=json.loads(Path(receipt).read_text())
        assert hashlib.sha256(Path(group['payload']).read_bytes()).hexdigest()==group['payload_sha256']
names=['scripts/offshell11/theta10_19term_full_symbol_cuda.cu',
       'results/direct_splitting_fourform330_d1_20261031/theta8_leading_projected_actions.bin']
names += sorted({json.loads(Path(r).read_text())['payload']
                 for row in x['grades'].values() for r in row['group_receipts']})
manifest=Path('results/direct_splitting_fourform330_d1_20261031/theta10_gpu_remote_input.sha256')
manifest.write_text(''.join(hashlib.sha256(Path(name).read_bytes()).hexdigest()+
                            '  '+Path(name).name+'\n' for name in names))
PY

ssh -o BatchMode=yes "$HOST" "mkdir -p $REMOTE"
rsync -az scripts/offshell11/theta10_19term_full_symbol_cuda.cu "$BASE"/theta10_gpu_remote_input.sha256 "$BASE"/theta8_leading_projected_actions.bin "$BASE"/theta10_19term_physical_k0_84p.bin "$BASE"/theta10_19term_physical_k1_36.bin "$BASE"/theta10_19term_physical_k1_126.bin "$BASE"/theta10_19term_physical_k2_84n.bin "$HOST:$REMOTE/"
ssh -o BatchMode=yes "$HOST" bash -s <<'REMOTE_SCRIPT'
set -euo pipefail
cd /tmp/theta10_19term
sha256sum -c theta10_gpu_remote_input.sha256
nvcc -std=c++20 -O3 -arch=sm_89 -o reduce theta10_19term_full_symbol_cuda.cu
sha256sum theta10_19term_full_symbol_cuda.cu theta8_leading_projected_actions.bin theta10_19term_physical_k0_84p.bin theta10_19term_physical_k1_36.bin theta10_19term_physical_k1_126.bin theta10_19term_physical_k2_84n.bin
A=theta8_leading_projected_actions.bin
K0=theta10_19term_physical_k0_84p.bin
K1A=theta10_19term_physical_k1_36.bin
K1B=theta10_19term_physical_k1_126.bin
K2=theta10_19term_physical_k2_84n.bin
./reduce "$A" j0_gpu_256.bin 0 256 0 0 0 "$K0" "$K1A" "$K1B"
./reduce "$A" j0_gpu_replay.bin 0 256 0 0 0 "$K0" "$K1A" "$K1B"
./reduce "$A" j0_gpu_128_sync.bin 0 128 1 0 0 "$K0" "$K1A" "$K1B"
./reduce "$A" j0_gpu_mut.bin 0 512 1 1 0 "$K0" "$K1A" "$K1B"
./reduce "$A" j1_gpu_256.bin 1 256 0 0 0 "$K1A" "$K1B" "$K2"
./reduce "$A" j1_gpu_replay.bin 1 256 0 0 0 "$K1A" "$K1B" "$K2"
./reduce "$A" j1_gpu_reverse.bin 1 512 1 0 0 "$K2" "$K1B" "$K1A"
./reduce "$A" j1_gpu_mut.bin 1 512 1 1 0 "$K1A" "$K1B" "$K2"
./reduce "$A" j2_gpu_256.bin 2 256 0 0 0 "$K2"
./reduce "$A" j2_gpu_replay.bin 2 256 0 0 0 "$K2"
./reduce "$A" j2_gpu_512_sync.bin 2 512 1 0 0 "$K2"
./reduce "$A" j2_gpu_mut.bin 2 512 1 1 0 "$K2"
compute-sanitizer --tool memcheck --error-exitcode=7 ./reduce "$A" j0_sanitize.bin 0 128 1 0 1000 "$K0"
compute-sanitizer --tool memcheck --error-exitcode=7 ./reduce "$A" j2_sanitize.bin 2 512 1 0 1000 "$K2"
compute-sanitizer --tool synccheck --error-exitcode=7 ./reduce "$A" j0_synccheck.bin 0 128 1 0 1000 "$K0"
compute-sanitizer --tool racecheck --error-exitcode=7 ./reduce "$A" j2_racecheck.bin 2 512 1 0 1000 "$K2"
sha256sum j?_gpu_256.bin j?_gpu_replay.bin j0_gpu_128_sync.bin j1_gpu_reverse.bin j2_gpu_512_sync.bin j?_gpu_mut.bin
for j in 0 1 2; do gzip -n -1 -c j"$j"_gpu_256.bin > j"$j"_gpu_256.bin.gz; done
REMOTE_SCRIPT
rsync -az "$HOST:$REMOTE/j0_gpu_256.bin.gz" "$HOST:$REMOTE/j1_gpu_256.bin.gz" "$HOST:$REMOTE/j2_gpu_256.bin.gz" "$BASE/"
python3 scripts/offshell11/direct_splitting_fourform330_d1_320_theta10_gpu_output_validate.py
python3 scripts/offshell11/direct_splitting_fourform330_d1_320_theta10_gpu_selected_cpu_check.py

