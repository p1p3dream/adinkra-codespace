#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
out=results/scalar_theta27_input_exports_v1
mkdir -p "$out" results/scalar_source_certificate_queue
exec 9>results/scalar_source_certificate_queue/queue.lock
flock -n 9 || { echo 'Existing scalar source queue active'; exit 75; }
trap 'status=$?; printf "exit=%s time=%s\n" "$status" "$(date -u +%FT%TZ)" > "$out/exit_status.txt"' EXIT
nvcc=/usr/local/cuda/bin/nvcc
basis=results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin
previous=results/scalar_theta29_curvature_extension_v1/device_report.json.bin
null=results/physical_null_graviton_arrow_v1/device_report.json.bin
weyl=results/scalar_graviton_polynomial_lift_v1/device_report.json.bin
"$nvcc" -O3 -lineinfo -std=c++17 -arch=sm_89 cuda/scalar_theta28_fourform_next_export.cu -o "$out/fourform_export"
"$nvcc" -O3 -lineinfo -std=c++17 -arch=sm_89 cuda/scalar_theta28_weyl_next_export.cu -o "$out/weyl_export"
for mode in memcheck racecheck; do
 /usr/local/cuda/bin/compute-sanitizer --tool "$mode" --error-exitcode 99 "$out/fourform_export" "$basis" "$previous" "$null" "$out/fourform_${mode}.json" "$out/fourform_${mode}.bin" > "$out/fourform_${mode}.log" 2>&1
 /usr/local/cuda/bin/compute-sanitizer --tool "$mode" --error-exitcode 99 "$out/weyl_export" "$basis" "$previous" "$null" "$weyl" "$out/weyl_${mode}.json" "$out/weyl_${mode}.bin" > "$out/weyl_${mode}.log" 2>&1
done
"$out/fourform_export" "$basis" "$previous" "$null" "$out/fourform.json" "$out/fourform.bin" > "$out/fourform.log"
"$out/weyl_export" "$basis" "$previous" "$null" "$weyl" "$out/weyl.json" "$out/weyl.bin" > "$out/weyl.log"
python3 - <<'PY'
import hashlib,json
from pathlib import Path
out=Path('results/scalar_theta27_input_exports_v1')
sha=lambda path:hashlib.sha256(path.read_bytes()).hexdigest()
for kind,upstream in [('fourform','scalar_theta28_dressed_fourform_v1'),('weyl','scalar_theta28_weyl_extension_v1')]:
 report=json.loads((out/f'{kind}.json').read_text())
 if report != json.loads((Path('results')/upstream/'device_report.json').read_text()): raise ValueError('upstream report drift')
 for mode,marker in [('memcheck','ERROR SUMMARY: 0 errors'),('racecheck','RACECHECK SUMMARY: 0 hazards displayed (0 errors, 0 warnings)')]:
  if marker not in (out/f'{kind}_{mode}.log').read_text(): raise ValueError('sanitizer gate')
  if json.loads((out/f'{kind}_{mode}.json').read_text()) != report or sha(out/f'{kind}_{mode}.bin') != sha(out/f'{kind}.bin'): raise ValueError('export replay mismatch')
# Metadata equality is a byte comparison, not host coefficient algebra.
with (out/'fourform.bin').open('rb') as a,(out/'weyl.bin').open('rb') as b:
 a.read(8);b.read(8)
 if a.read((4*35960+32*2048)*4) != b.read((4*35960+32*2048)*4): raise ValueError('source catalog disagreement')
paths=[Path('cuda/scalar_theta28_fourform_next_export.cu'),Path('cuda/scalar_theta28_weyl_next_export.cu'),Path('scripts/run_scalar_theta27_input_exports.sh')]+list(out.glob('*.bin'))+list(out.glob('*.json'))+list(out.glob('*.log'))+[out/'fourform_export',out/'weyl_export']
record={'schema':'theta27-input-export-replay-v1','passed':True,'records':[{'path':str(p),'sha256':sha(p)} for p in paths if p.name not in ('queue.log','report.json')],'scope':'Input export replay and sanitizer checks; no new independent mathematical result.'}
(out/'report.json').write_text(json.dumps(record,indent=2)+'\n')
print(json.dumps({'passed':True,'source_catalogs_equal':True}))
PY
