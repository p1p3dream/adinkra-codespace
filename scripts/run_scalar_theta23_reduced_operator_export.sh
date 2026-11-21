#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
out=results/scalar_theta23_reduced_operator_export_v1
mkdir -p "$out" results/scalar_source_certificate_queue
exec 9>results/scalar_source_certificate_queue/queue.lock
flock 9
trap 'status=$?; printf "exit=%s time=%s\n" "$status" "$(date -u +%FT%TZ)" > "$out/exit_status.txt"' EXIT
binary="$out/operator_export"
/usr/local/cuda/bin/nvcc -O3 -lineinfo -std=c++17 -arch=sm_89 cuda/scalar_theta23_reduced_operator_export.cu -o "$binary"
inputs=(results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin results/physical_curvature_chain_map_v1/device_report.json.bin results/scalar_gravitino_polynomial_lift_v1/device_report.json.bin results/scalar_theta24_reduced_weyl_operator_export_v1/device_report.json.bin results/scalar_theta24_fourform_operator_export_v1/device_report.bin results/physical_null_graviton_arrow_v1/device_report.json.bin)
for mode in memcheck synccheck; do
 /usr/local/cuda/bin/compute-sanitizer --tool "$mode" --error-exitcode 99 "$binary" "${inputs[@]}" "$out/$mode.json" > "$out/$mode.log" 2>&1
done
for mode in device_report replay_report; do
 "$binary" "${inputs[@]}" "$out/$mode.json" > "$out/$mode.log" 2>&1
done
python3 - <<'PY'
import hashlib,json
from pathlib import Path
out=Path('results/scalar_theta23_reduced_operator_export_v1')
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
value=json.loads((out/'device_report.json').read_text())
if not value['passed'] or value['shared_memory_kernels']!=0:raise ValueError('device gate')
for mode in ('memcheck','synccheck','replay_report'):
 if json.loads((out/f'{mode}.json').read_text())!=value:raise ValueError('replay mismatch')
 if mode!='replay_report' and 'ERROR SUMMARY: 0 errors' not in (out/f'{mode}.log').read_text():raise ValueError('sanitizer gate')
 if sha(out/f'{mode}.json.bin')!=sha(out/'device_report.json.bin'):raise ValueError('payload mismatch')
for mode in ('memcheck','synccheck','replay_report'):
 p=out/f'{mode}.json.bin';p.unlink();p.hardlink_to(out/'device_report.json.bin')
paths=[Path(p) for p in ['cuda/scalar_theta23_reduced_operator_export.cu','scripts/run_scalar_theta23_reduced_operator_export.sh','cuda/scalar_theta29_operator_library.cuh','cuda/null_offshell_closure_defect.cu','cuda/physical_null_susy_closure.cu','cuda/physical_null_graviton_arrow.cu','results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin','results/physical_curvature_chain_map_v1/device_report.json.bin','results/scalar_gravitino_polynomial_lift_v1/device_report.json.bin','results/scalar_theta24_reduced_weyl_operator_export_v1/device_report.json.bin','results/scalar_theta24_reduced_weyl_operator_export_v1/report.json','results/scalar_theta24_fourform_operator_export_v1/device_report.bin','results/physical_null_graviton_arrow_v1/device_report.json.bin','docs/adynkra-11d-null-boost-support-reduction-20260912.md']]
paths += [p for p in out.iterdir() if p.is_file() and p.name not in ('report.json','queue.log','exit_status.txt','probe.log','probe_report.json','probe_report.json.bin')]
(out/'report.json').write_text(json.dumps({'schema':'theta23-reduced-operator-export-replay-v1','passed':True,'records':[{'path':str(p),'sha256':sha(p)} for p in paths],'concurrency_validation':'Every launched kernel is checked at runtime to have zero static shared memory; no dynamic shared allocations. Full-source memcheck and synccheck, two exact replays, and per-thread/atomic global-write ownership. Racecheck only detects shared-memory hazards and is not substituted for global-memory reasoning.'},indent=2)+'\n')
print(json.dumps({'passed':True}))
PY
