#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
out=results/scalar_theta27_operator_export_v1
mkdir -p "$out" results/scalar_source_certificate_queue
exec 9>results/scalar_source_certificate_queue/queue.lock
flock -n 9 || { echo 'Existing scalar source queue active'; exit 75; }
trap 'status=$?; printf "exit=%s time=%s\n" "$status" "$(date -u +%FT%TZ)" > "$out/exit_status.txt"' EXIT
binary="$out/operator_export"
/usr/local/cuda/bin/nvcc -O3 -lineinfo -std=c++17 -arch=sm_89 cuda/scalar_theta27_operator_export.cu -o "$binary"
inputs=(results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin results/physical_curvature_chain_map_v1/device_report.json.bin results/scalar_gravitino_polynomial_lift_v1/device_report.json.bin results/scalar_theta27_input_exports_v1/weyl.bin results/scalar_theta27_input_exports_v1/fourform.bin results/physical_null_graviton_arrow_v1/device_report.json.bin)
for mode in memcheck racecheck; do
 /usr/local/cuda/bin/compute-sanitizer --tool "$mode" --error-exitcode 99 "$binary" "${inputs[@]}" "$out/${mode}.json" "$out/${mode}.bin" > "$out/${mode}.log" 2>&1
done
"$binary" "${inputs[@]}" "$out/device_report.json" "$out/basis.bin" > "$out/device_report.log"
python3 - <<'PY'
import hashlib,json
from pathlib import Path
out=Path('results/scalar_theta27_operator_export_v1')
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
original=json.loads(Path('results/scalar_theta27_ambient_obstruction_v1/device_report.json').read_text())
for mode,marker in [('memcheck','ERROR SUMMARY: 0 errors'),('racecheck','RACECHECK SUMMARY: 0 hazards displayed (0 errors, 0 warnings)')]:
 if json.loads((out/f'{mode}.json').read_text()) != original or marker not in (out/f'{mode}.log').read_text(): raise ValueError('export gate')
 if sha(out/f'{mode}.bin') != sha(out/'basis.bin'): raise ValueError('basis replay mismatch')
if json.loads((out/'device_report.json').read_text()) != original: raise ValueError('upstream mismatch')
paths=[Path('cuda/scalar_theta27_operator_export.cu'),Path('scripts/run_scalar_theta27_operator_export.sh'),Path('results/scalar_theta27_ambient_obstruction_v1/report.json')]+[p for p in out.iterdir() if p.name not in ('report.json','queue.log','exit_status.txt') and p.is_file()]
report={'schema':'theta27-operator-export-replay-v1','passed':True,'records':[{'path':str(p),'sha256':sha(p)} for p in paths],'scope':'Replayed operator export, not an additional irreducibility result.'}
(out/'report.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({'passed':True}))
PY
