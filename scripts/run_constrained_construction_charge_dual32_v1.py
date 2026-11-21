#!/usr/bin/env python3
"""Validate and seal the bounded covariant-D Weyl source quartic."""
import hashlib,json,re,subprocess,time
from pathlib import Path
root=Path(__file__).resolve().parents[1]
out=root/'results/constrained_construction_charge_dual32_v1';out.mkdir(exist_ok=True)
binary=out/'probe';sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
source=root/'results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin'
if sha(source)!='330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b':raise RuntimeError('gamma binding')
prior=root/'results/constrained_construction_fock256_join_v1/sealed_report.json'
if sha(prior)!='755fb426995529bc33fb01eb413f52a7660929f7b8c25968467078ccdc0e9014':raise RuntimeError('join binding')
seen=set()
def bind(p):
    if p in seen:return
    seen.add(p)
    for name in re.findall(r'^#include "([^"]+)"',p.read_text(),re.M):bind(p.parent/name)
bind(root/'cuda/constrained_construction_charge_dual32_v1.cu')
seen.update([source,prior,Path(__file__).resolve(),root/'docs/constrained-construction-charge-dual32-frozen-gate-20260913.md',root/'src/eleven_dimensional_prepotential.rs',root/'cuda/momentum_quartic_scalar_seed_v1.cu',root/'cuda/graviton_repair_ray_pbw_shared_v2.cuh',root/'cuda/graviton_repair_little_group_54_shared_v2.cuh',root/'docs/adynkra-11d-exterior-clifford-regular-bridge-proof-20260913.md'])
records=[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(seen)]
(out/'input_bindings.json').write_text(json.dumps(records,indent=2)+'\n')
values=[]
for mode in ('normal','memcheck','synccheck','replay'):
    path=out/(mode+'.json');log=out/(mode+'.log')
    if path.exists() or log.exists():raise RuntimeError('refusing overwrite')
    cmd=[str(binary),str(source),str(path)]
    if mode in ('memcheck','synccheck'):cmd=['/usr/local/cuda/bin/compute-sanitizer','--tool',mode,'--error-exitcode','9']+cmd
    (out/'progress.json').write_text(json.dumps({'state':'running','mode':mode,'completed':len(values)})+'\n')
    start=time.monotonic()
    with log.open('w') as f:subprocess.run(cmd,cwd=root,stdout=f,stderr=subprocess.STDOUT,check=True)
    value=json.loads(path.read_text())
    if not value['passed'] or not value['characteristic_zero'] or value['complete_source_bridge_proved'] or value['fixed_p_C_bridge_proved']:raise RuntimeError('scope/gate')
    if mode in ('memcheck','synccheck') and 'ERROR SUMMARY: 0 errors' not in log.read_text():raise RuntimeError('sanitizer marker')
    values.append(value)
    if value!=values[0] or sha(Path(str(path)+'.bin'))!=sha(out/'normal.json.bin'):raise RuntimeError('replay drift')
    print(json.dumps({'mode':mode,'wall_seconds':time.monotonic()-start,'report':value}),flush=True)
for rec in records:
    if sha(root/rec['path'])!=rec['sha256']:raise RuntimeError('input drift')
files=list(out.glob('*.json'))+list(out.glob('*.bin'))+list(out.glob('*.log'))
report={'schema':'constrained-construction-charge-dual32-v1','passed':True,'inputs':records,'artifacts':[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(files) if p.name not in ('run.log','sealed_report.json','progress.json')],'binary_sha256':sha(binary),'boundary':'Exact candidate32-label and actual55-source-generator identities; complete fixed-momentum source bridge remains unproved.'}
(out/'sealed_report.json').write_text(json.dumps(report,indent=2)+'\n')
(out/'progress.json').write_text(json.dumps({'state':'completed','modes':4})+'\n')
print(json.dumps({'sealed':True,'sha256':sha(out/'sealed_report.json')}),flush=True)
