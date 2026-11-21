#!/usr/bin/env python3
"""Run exact mixed-residual diagnostics with frozen input and replay bindings."""
import hashlib
import json
from pathlib import Path
import subprocess
import time

root=Path(__file__).resolve().parents[1]
out=root/'results/constrained_construction_graviton_dual_norm_v1'
out.mkdir(exist_ok=True)
binary=out/'probe'
basis=root/'results/scalar_polynomial_graviton_descendants_v1/device.json.bin'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
records=[]
for p in [basis,root/'results/scalar_polynomial_graviton_descendants_v1/validation_report.json',root/'results/scalar_quartic_graviton_weight_probe_v1/validation_report.json',root/'results/scalar_quartic_graviton_weight_probe_v1/device.json',root/'src/eleven_dimensional_prepotential.rs',root/'docs/adynkra-11d-filtered-scalar-degree30-global-graviton-lift-proof-20260913.md',root/'results/constrained_scalar_hook31000_anchor_physical_v1/sealed_report.json']:
    records.append({'path':str(p.relative_to(root)),'sha256':sha(p)})
source=root/'cuda/constrained_construction_graviton_dual_norm_v1.cu'
seen=set()
def bind(p):
    if p in seen:return
    seen.add(p)
    import re
    for rel in re.findall(r'^#include "([^"]+)"',p.read_text(),re.M):
        q=p.parent/rel
        if q.exists():bind(q)
bind(source)
seen.update([Path(__file__).resolve(),root/'docs/constrained-construction-graviton-dual-normalization-frozen-gate-20260913.md'])
records += [{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(seen)]
(out/'input_bindings.json').write_text(json.dumps(records,indent=2)+'\n')
values=[]
for mode in ['normal','memcheck','synccheck','replay']:
    path=out/(mode+'.json')
    command=[str(binary),str(basis),str(path)]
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
report={'schema':'constrained-construction-graviton-dual-norm-run-v1','passed':True,'inputs':records,'artifacts':[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(files) if p.name not in ('run.log','sealed_report.json')],'binary_sha256':sha(binary),'boundary':'Primitive graviton dual normalization and descendant ratios only.'}
(out/'sealed_report.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({'sealed':True,'sha256':sha(out/'sealed_report.json')}),flush=True)
