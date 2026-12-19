#!/usr/bin/env python3
"""Seal an exact two-copy exterior target basis, not a supercharge matrix."""
import hashlib,json,subprocess,time
from pathlib import Path
root=Path(__file__).resolve().parents[1]
out=root/'results/constrained_construction_01001_target15_v1';out.mkdir(exist_ok=True)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
fixed={
'data/eleven_dimensional_spinor_bridge/level17_01001_highest_weight_kernel_1.i16le':'657319b79038b678e2dc00433ee96d8aa586d35665b8f9ae65c0cf3b949cb12a',
'data/eleven_dimensional_spinor_bridge/level17_01001_highest_weight_kernel_2.i16le':'c93fe55ee353e298eed86695475350970dc6b38f9edfacbac2572097bf55d41a',
'results/adynkra_11d_spinor_bridge_kernel_validation.json':'c1f8b7d63aff1bc2bd4a66a227493473f5f9edab93e49bb2b963cc57e8190ce3',
'results/adynkra_11d_prepotential_inventory_validation.json':'f000732f083d9b85c15e5934b03833cd51caf50a4eadf9ccb10d1c46ca661ba8'}
for p,h in fixed.items():
    if sha(root/p)!=h:raise RuntimeError('binding '+p)
source=(root/'src/eleven_dimensional_prepotential.rs').read_text()
fixture_lines=source.split('const LOWER_LEVEL_FIXTURES: [&str; 17] = [',1)[1].split('];',1)[0].strip().splitlines()
assert '2*01001' in fixture_lines[15].split('"')[1].split()
files=[root/p for p in fixed]+[Path(__file__).resolve(),root/'cuda/constrained_construction_01001_target15_v1.cu',root/'cuda/scalar_constraint_weight_basis.cuh',root/'src/eleven_dimensional_prepotential.rs',root/'src/eleven_dimensional_spinor_bridge_kernels.rs',root/'docs/constrained-construction-01001-target15-frozen-gate-20260913.md']
records=[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in files]
(out/'input_bindings.json').write_text(json.dumps(records,indent=2)+'\n')
args=[str(root/p) for p in list(fixed)[:2]];first=None
for mode in ('normal','memcheck','synccheck','replay'):
    dest=out/(mode+'.json');log=out/(mode+'.log')
    if dest.exists() or log.exists():raise RuntimeError('refusing overwrite')
    cmd=[str(out/'probe')]+args+[str(dest)]
    if mode in ('memcheck','synccheck'):cmd=['/usr/local/cuda/bin/compute-sanitizer','--tool',mode,'--error-exitcode','9']+cmd
    start=time.monotonic()
    with log.open('w') as f:subprocess.run(cmd,cwd=root,stdout=f,stderr=subprocess.STDOUT,check=True)
    value=json.loads(dest.read_text())
    assert value['passed'] and value['characteristic_zero'] and not value['wedge_matrix_exported']
    assert value['dual_checks']==252162 and value['raising_checks']==3021316 and value['minor'] and value['mutation_detected']
    if mode in ('memcheck','synccheck'):assert 'ERROR SUMMARY: 0 errors' in log.read_text()
    if first is None:first=value
    assert value==first and sha(Path(str(dest)+'.bin'))==sha(out/'normal.json.bin')
    print(json.dumps({'mode':mode,'seconds':time.monotonic()-start,'report':value}),flush=True)
for rec in records:assert sha(root/rec['path'])==rec['sha256']
artifacts=[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(out.glob('*')) if p.suffix in ('.json','.bin','.log') and p.name not in ('run.log','sealed_report.json')]
report={'schema':'constrained-construction-01001-target15-v1','passed':True,'inputs':records,'artifacts':artifacts,'binary_sha256':sha(out/'probe'),'boundary':'Complete normalized degree15 01001 exterior highest basis only; no Q or wedge multiplicity matrix exported.'}
(out/'sealed_report.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({'sealed':True,'sha256':sha(out/'sealed_report.json')}),flush=True)
