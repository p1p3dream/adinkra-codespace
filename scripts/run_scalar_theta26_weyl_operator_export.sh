#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
out=results/scalar_theta26_weyl_operator_export_v1
mkdir -p "$out" results/scalar_source_certificate_queue
exec 9>results/scalar_source_certificate_queue/queue.lock
flock 9
trap 'status=$?; printf "exit=%s time=%s\n" "$status" "$(date -u +%FT%TZ)" > "$out/exit_status.txt"' EXIT
binary="$out/operator_export"
/usr/local/cuda/bin/nvcc -O3 -lineinfo -std=c++17 -arch=sm_89 cuda/scalar_theta26_weyl_operator_export.cu -o "$binary"
inputs=(results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin results/scalar_theta27_operator_export_v1/basis.bin results/scalar_theta26_fourform_operator_export_v1/device_report.bin results/scalar_graviton_polynomial_lift_v1/device_report.json.bin)
for mode in memcheck racecheck; do
 /usr/local/cuda/bin/compute-sanitizer --tool "$mode" --error-exitcode 99 "$binary" "${inputs[@]}" "$out/$mode.json" > "$out/$mode.log" 2>&1
done
for mode in device_report replay_report; do
 "$binary" "${inputs[@]}" "$out/$mode.json" > "$out/$mode.log"
done
python3 - <<'PY'
import hashlib,json
from pathlib import Path
out=Path('results/scalar_theta26_weyl_operator_export_v1')
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
value=json.loads((out/'device_report.json').read_text())
if not value['passed'] or value['eligible'] != 828296:raise ValueError('device gate')
for mode,marker in [('memcheck','ERROR SUMMARY: 0 errors'),('racecheck','RACECHECK SUMMARY: 0 hazards displayed (0 errors, 0 warnings)'),('replay_report','')]:
 if json.loads((out/f'{mode}.json').read_text()) != value or marker not in (out/f'{mode}.log').read_text():raise ValueError('replay gate')
 if sha(out/f'{mode}.json.operators.bin') != sha(out/'device_report.json.operators.bin'):raise ValueError('payload replay mismatch')
for mode in ('memcheck','racecheck','replay_report'):
 p=out/f'{mode}.json.operators.bin'
 p.unlink();p.hardlink_to(out/'device_report.json.operators.bin')
paths=[Path(p) for p in ['cuda/scalar_theta26_weyl_operator_export.cu','scripts/run_scalar_theta26_weyl_operator_export.sh','results/scalar_theta27_operator_export_v1/report.json','results/scalar_theta27_ambient_obstruction_v1/report.json','results/scalar_graviton_polynomial_lift_v1/report.json','results/scalar_theta26_fourform_operator_export_v1/report.json','results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin','results/scalar_theta27_operator_export_v1/basis.bin','results/scalar_theta26_fourform_operator_export_v1/device_report.bin','results/scalar_graviton_polynomial_lift_v1/device_report.json.bin','cuda/scalar_theta28_ambient_operator_library.cuh','cuda/scalar_theta29_operator_library.cuh','cuda/null_offshell_closure_defect.cu','cuda/physical_null_susy_closure.cu','cuda/physical_null_graviton_arrow.cu']]+[p for p in out.iterdir() if p.is_file() and p.name not in ('report.json','queue.log','exit_status.txt')]
report={'schema':'theta26-weyl-operator-export-replay-v1','passed':True,'records':[{'path':str(p),'sha256':sha(p)} for p in paths],'scope':'Exact descended operator and independent target export; not an additional irreducibility theorem.'}
(out/'report.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({'passed':True}))
PY
