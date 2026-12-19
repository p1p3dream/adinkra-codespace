#!/usr/bin/env python3
"""Validate the exact vacuum/creation convention join and immutable inputs."""
import hashlib
import json
from pathlib import Path
import re
import subprocess
import time
root=Path(__file__).resolve().parents[1]
out=root/'results/constrained_construction_fock256_join_v1'
out.mkdir(exist_ok=True)
binary=out/'probe'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
inputs=[root/p for p in ('results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin','results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin','results/physical_null_susy_closure_v1/device_report.json.bin','results/physical_null_graviton_arrow_v1/device_report.json.bin')]
priors=[root/p for p in ('results/constrained_scalar_hook31000_anchor_physical_v1/sealed_report.json','results/scalar_120_null_symbol_v3/sealed_report.json','results/physical_null_susy_closure_v1/report.json')]
for p in priors:
    if not json.loads(p.read_text())['passed']:raise RuntimeError('prior failed')
expected={str(p.relative_to(root)):sha(p) for p in inputs}
if expected[str(inputs[0].relative_to(root))]!='9e93baf58e60ccd9b4e2be2eab2ca722a03c770dfabacb6619056ae901ce2044':raise RuntimeError('physical binding')
if expected[str(inputs[2].relative_to(root))]!='69891cf1e52815a03b0140617985204440de16c8b6acbf8e1d6a9b8b774482a6':raise RuntimeError('physical charge binding')
if expected[str(inputs[3].relative_to(root))]!='b1d12e54191faa0c362d991ee6c985a5a30cd6d07c8dc99671567452957b3378':raise RuntimeError('physical representatives binding')
old=json.loads(priors[1].read_text())
if old['artifacts'][str(inputs[1].relative_to(root))]!=sha(inputs[1]):raise RuntimeError('canonical binding')
seen=set()
def bind(p):
    if p in seen:return
    seen.add(p)
    for name in re.findall(r'^#include "([^"]+)"',p.read_text(),re.M):bind(p.parent/name)
bind(root/'cuda/constrained_construction_fock256_join_v1.cu')
seen.update(inputs+priors+[Path(__file__).resolve(),root/'docs/constrained-construction-fock256-join-frozen-gate-20260913.md'])
records=[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(seen)]
(out/'input_bindings.json').write_text(json.dumps(records,indent=2)+'\n')
values=[]
for mode in ('normal','memcheck','synccheck','replay'):
    path=out/(mode+'.json');log=out/(mode+'.log')
    if path.exists() or log.exists():raise RuntimeError('refusing overwrite')
    if path.resolve() in [p.resolve() for p in inputs] or Path(str(path)+'.bin').resolve() in [p.resolve() for p in inputs]:raise RuntimeError('output aliases input')
    cmd=[str(binary),*map(str,inputs),str(path)]
    if mode in ('memcheck','synccheck'):cmd=['/usr/local/cuda/bin/compute-sanitizer','--tool',mode,'--error-exitcode','9']+cmd
    start=time.monotonic()
    (out/'progress.json').write_text(json.dumps({'state':'running','mode':mode,'completed':len(values)})+'\n')
    with log.open('w') as f:subprocess.run(cmd,cwd=root,stdout=f,stderr=subprocess.STDOUT,check=True)
    value=json.loads(path.read_text())
    if not value['passed'] or not value['characteristic_zero'] or value['physical_socle_verified'] or value['irreducibility_proved']:raise RuntimeError('scope/gate')
    if mode in ('memcheck','synccheck') and 'ERROR SUMMARY: 0 errors' not in log.read_text():raise RuntimeError('sanitizer marker')
    values.append(value)
    if value!=values[0] or sha(Path(str(path)+'.bin'))!=sha(out/'normal.json.bin'):raise RuntimeError('replay drift')
    print(json.dumps({'mode':mode,'wall_seconds':time.monotonic()-start,'report':value}),flush=True)
for rec in records:
    if sha(root/rec['path'])!=rec['sha256']:raise RuntimeError('input drift')
files=list(out.glob('*.json'))+list(out.glob('*.bin'))+list(out.glob('*.log'))+list(out.glob('*.source.cu'))+list(out.glob('*.sha256'))
report={'schema':'constrained-construction-fock256-join-v1','passed':True,'inputs':records,'artifacts':[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(files) if p.name not in ('run.log','sealed_report.json','progress.json')],'binary_sha256':sha(binary),'boundary':'Exact Clifford convention join only; no physical socle or irreducibility result.'}
(out/'sealed_report.json').write_text(json.dumps(report,indent=2)+'\n')
(out/'progress.json').write_text(json.dumps({'state':'completed','modes':4})+'\n')
print(json.dumps({'sealed':True,'sha256':sha(out/'sealed_report.json')}),flush=True)
