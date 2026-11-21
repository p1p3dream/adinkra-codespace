#!/usr/bin/env python3
"""Run exact mixed-residual diagnostics with frozen input and replay bindings."""
import hashlib
import json
from pathlib import Path
import subprocess
import time

root=Path(__file__).resolve().parents[1]
out=root/'results/constrained_construction_weyl991_v2'
out.mkdir(exist_ok=True)
binary=out/'probe'
basis=root/'results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin'
mixed=root/'results/constrained_construction_mixed991_v1/normal.json.bin'
coeff=root/'results/scalar_graviton_polynomial_lift_v1/device_report.json.bin'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
records=[]
for p in [root/'results/scalar_graviton_polynomial_lift_v1/report.json',root/'results/constrained_construction_kernel_d991_v1/sealed_report.json',basis,mixed,root/'results/constrained_construction_mixed991_v1/sealed_report.json',root/'results/constrained_construction_curl991_v1/sealed_report.json',root/'results/constrained_construction_boson_spinor_relax_v2/sealed_report.json',root/'results/constrained_construction_boson_spinor_relax_v2/normal.json.bin',root/'results/constrained_construction_boson_tensor1408_v1/sealed_report.json',root/'results/constrained_construction_boson_tensor1408_v1/normal.json.bin',coeff,root/'results/euler_factor_26_v1/report.json',root/'results/h_spinor_1760_physical_join_v1/report.json']:
    records.append({'path':str(p.relative_to(root)),'sha256':sha(p)})
source=root/'cuda/constrained_construction_weyl991_v2.cu'
seen=set()
def bind(p):
    if p in seen:return
    seen.add(p)
    import re
    for rel in re.findall(r'^#include "([^"]+)"',p.read_text(),re.M):
        q=p.parent/rel
        if q.exists():bind(q)
bind(source)
seen.update([Path(__file__).resolve(),root/'docs/constrained-construction-weyl991-membership-frozen-v2-gate-20260913.md'])
records += [{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(seen)]
(out/'input_bindings.json').write_text(json.dumps(records,indent=2)+'\n')
values=[]
for mode in ['normal','memcheck','synccheck','replay']:
    path=out/(mode+'.json')
    command=[str(binary),str(basis),str(mixed),str(coeff),str(path)]
    if mode in ('memcheck','synccheck'):
        command=['/usr/local/cuda/bin/compute-sanitizer','--tool',mode,'--error-exitcode','9']+command
    start=time.monotonic()
    with (out/(mode+'.log')).open('w') as f:subprocess.run(command,cwd=root,stdout=f,stderr=subprocess.STDOUT,check=True)
    value=json.loads(path.read_text())
    if not value['passed'] or value['bad'] or value['dot_bad']:raise RuntimeError('producer gate')
    if mode in ('memcheck','synccheck') and 'ERROR SUMMARY: 0 errors' not in (out/(mode+'.log')).read_text():raise RuntimeError('sanitizer marker')
    values.append(value)
    print(json.dumps({'mode':mode,'wall_seconds':time.monotonic()-start,'report':value}),flush=True)
    if values[-1]!=values[0] or sha(Path(str(path)+'.bin'))!=sha(out/'normal.json.bin'):raise RuntimeError('replay drift')
for rec in records:
    if sha(root/rec['path'])!=rec['sha256']:raise RuntimeError('input drift')
files=list(out.glob('*.json'))+list(out.glob('*.bin'))+list(out.glob('*.log'))
report={'schema':'constrained-construction-weyl991-run-v2','passed':True,'inputs':records,'artifacts':[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(files) if p.name not in ('run.log','sealed_report.json')],'binary_sha256':sha(binary),'boundary':'Saved witness Weyl image membership and one covariant curl candidate; no full repair.'}
(out/'sealed_report.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({'sealed':True,'sha256':sha(out/'sealed_report.json')}),flush=True)
