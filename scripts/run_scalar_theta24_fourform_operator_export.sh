#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
out=results/scalar_theta24_fourform_operator_export_v1
mkdir -p "$out" results/scalar_source_certificate_queue
exec 9>results/scalar_source_certificate_queue/queue.lock
flock 9
trap 'status=$?; printf "exit=%s time=%s\n" "$status" "$(date -u +%FT%TZ)" > "$out/exit_status.txt"' EXIT
binary="$out/operator_export"
/usr/local/cuda/bin/nvcc -O3 -lineinfo -std=c++17 -arch=sm_89 cuda/scalar_theta24_fourform_operator_export.cu -o "$binary"
inputs=(results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin results/scalar_theta25_operator_export_v1/device_report.json.operators.bin results/physical_null_graviton_arrow_v1/device_report.json.bin)
for mode in memcheck synccheck; do
 /usr/local/cuda/bin/compute-sanitizer --tool "$mode" --error-exitcode 99 "$binary" "${inputs[@]}" "$out/$mode" > "$out/$mode.log" 2>&1
done
for mode in device_report replay_report; do
 "$binary" "${inputs[@]}" "$out/$mode" > "$out/$mode.log" 2>&1
done
python3 - <<'PY'
import hashlib,json
from pathlib import Path
out=Path('results/scalar_theta24_fourform_operator_export_v1')
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
paths=[]
for dep in [Path('results/scalar_theta25_operator_export_v1/report.json'),Path('results/h_spinor_1760_physical_join_v1/report.json'),Path('results/physical_null_graviton_arrow_v1/report.json')]:
 prior=json.loads(dep.read_text())
 if not prior['passed']:raise ValueError('dependency failed')
 paths.append(dep)
 records=prior.get('records',prior.get('sources',[])+prior.get('artifacts',[])+prior.get('historical_sources',[]))
 for record in records:
  p=Path(record['path'])
  if sha(p)!=record['sha256']:raise ValueError(f'dependency drift: {p}')
  paths.append(p)
value=json.loads((out/'device_report.json').read_text())
if not value['passed'] or value['shared_memory_kernels']!=0:raise ValueError('device gate')
for mode in ('memcheck','synccheck','replay_report'):
 if json.loads((out/f'{mode}.json').read_text())!=value:raise ValueError('replay mismatch')
 if mode!='replay_report' and 'ERROR SUMMARY: 0 errors' not in (out/f'{mode}.log').read_text():raise ValueError('sanitizer gate')
 if sha(out/f'{mode}.bin')!=sha(out/'device_report.bin'):raise ValueError('payload mismatch')
for mode in ('memcheck','synccheck','replay_report'):
 p=out/f'{mode}.bin';p.unlink();p.hardlink_to(out/'device_report.bin')
paths += [Path(p) for p in ['cuda/scalar_theta24_fourform_operator_export.cu','scripts/run_scalar_theta24_fourform_operator_export.sh','cuda/scalar_theta28_ambient_operator_library.cuh','cuda/scalar_theta29_operator_library.cuh','cuda/null_offshell_closure_defect.cu','cuda/physical_null_susy_closure.cu','cuda/physical_null_graviton_arrow.cu']]
paths += [out/'operator_export']
for mode in ('memcheck','synccheck','device_report','replay_report'):
 paths += [out/f'{mode}.bin',out/f'{mode}.json',out/f'{mode}.log']
paths=list(dict.fromkeys(paths))
(out/'report.json').write_text(json.dumps({'schema':'theta24-fourform-operator-export-replay-v1','passed':True,'records':[{'path':str(p),'sha256':sha(p)} for p in paths],'concurrency_validation':'Every launched kernel has zero static shared memory, verified at runtime; no dynamic shared allocations. Full-source memcheck and synccheck, two exact replays, unique or atomic global writes; compare-swap sort pairs have exclusive ownership.'},indent=2)+'\n')
print(json.dumps({'passed':True}))
PY
