#!/usr/bin/env python3
"""Run and seal the exact global superspin convention gate."""
import fcntl
import hashlib
import json
import re
import subprocess
import time
from pathlib import Path

root=Path(__file__).resolve().parents[1]
out=root/'results/constrained_construction_global_superspin_convention_v1'
out.mkdir(exist_ok=True)
binary=out/'probe'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def write(path,value):
    tmp=path.with_suffix(path.suffix+'.tmp');tmp.write_text(json.dumps(value,indent=2)+'\n');tmp.replace(path)

gamma=root/'results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin'
dual_seal=root/'results/constrained_construction_charge_dual32_v1/sealed_report.json'
dual=root/'results/constrained_construction_charge_dual32_v1/normal.json.bin'
bridge=root/'results/constrained_construction_regular_cyclic_source_bridge_v1/sealed_report.json'
if sha(gamma)!='330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b':raise RuntimeError('gamma drift')
if sha(dual_seal)!='3bdae8a7d446be4c9ddc9e77f3e15ec6cbb2972db9a75e74b936d4aea1cd3f9c':raise RuntimeError('dual seal drift')
if sha(bridge)!='f60e0f05db0da65bf9e6258778984b26fc293addbbe5a6f27c8e5803505d64c4':raise RuntimeError('bridge seal drift')
dual_value=json.loads(dual_seal.read_text())
dual_hash=next(x['sha256'] for x in dual_value['artifacts'] if x['path']==str(dual.relative_to(root)))
if sha(dual)!=dual_hash:raise RuntimeError('dual payload drift')
source=root/'cuda/constrained_construction_global_superspin_convention_v1.cu'
paths={source,Path(__file__).resolve(),gamma,dual_seal,dual,bridge,
 root/'docs/constrained-construction-global-superspin-convention-frozen-gate-20260913.md',
 root/'docs/constrained-construction-global-superspin-convention-proof-20260913.md'}
seen=set()
def bind(p):
    if p in seen:return
    seen.add(p);paths.add(p)
    for name in re.findall(r'^#include "([^"]+)"',p.read_text(),re.M):bind(p.parent/name)
bind(source)
records=[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(paths)]
write(out/'input_bindings.json',records)
expected={'passed':True,'bad':0,'clifford_checks':121*1024,'source_metric_checks':11*1024,'gamma3_antisymmetry_checks':165*1024,'covariance_checks':11*165*1024,'wedge_pivot_checks':45*45,'wedge_kernel_checks':10*165,'slash_rank':16,'delta_QQ_coefficient':'+1/48','wedge_rank':45,'wedge_kernel_dimension':10,'transverse_rotation_components':36,'null_rotation_components':9,'joint_kernel_on_actual_image_computed':False,'off_shell_irreducibility_proved':False}
stages=[];baseline=None
for mode in ('memcheck','synccheck','normal','replay'):
    report,log=out/(mode+'.json'),out/(mode+'.log')
    if report.exists() or log.exists():raise RuntimeError('refusing overwrite')
    cmd=[str(binary),str(gamma),str(dual),str(report)]
    if mode in ('memcheck','synccheck'):cmd=['/usr/local/cuda/bin/compute-sanitizer','--tool',mode,'--error-exitcode','99',*cmd]
    write(out/'progress.json',{'state':'waiting_for_gpu_lock','mode':mode,'completed':stages})
    with (root/'results/scalar_source_certificate_queue/queue.lock').open('w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        write(out/'progress.json',{'state':'running','mode':mode,'completed':stages})
        start=time.monotonic()
        with log.open('w') as stream:subprocess.run(cmd,cwd=root,stdout=stream,stderr=subprocess.STDOUT,check=True)
    value=json.loads(report.read_text());controls=value.pop('negative_controls',0)
    if value!=expected or controls<=0:raise RuntimeError('result or control mismatch')
    if mode in ('memcheck','synccheck') and 'ERROR SUMMARY: 0 errors' not in log.read_text():raise RuntimeError('missing sanitizer marker')
    payload=Path(str(report)+'.bin');current=(value,controls,sha(payload))
    if baseline is None:baseline=current
    elif current!=baseline:raise RuntimeError('replay drift')
    stages.append({'mode':mode,'wall_seconds':time.monotonic()-start,'report_sha256':sha(report),'log_sha256':sha(log),'payload_sha256':current[2]})
    write(out/'progress.json',{'state':'stage_passed','completed':stages});print(json.dumps(stages[-1]),flush=True)
if records!=[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(paths)]:raise RuntimeError('input drift')
write(out/'validation_report.json',{'schema':'constrained-construction-global-superspin-convention-validation-v1','passed':True,'stages':stages,'negative_controls':baseline[1],**expected})
artifacts=[]
for p in sorted(out.iterdir()):
    if p.name not in ('probe','run.log','progress.json','sealed_report.json'):artifacts.append({'path':str(p.relative_to(root)),'sha256':sha(p)})
seal={'schema':'constrained-construction-global-superspin-convention-v1','passed':True,'inputs':records,'artifacts':artifacts,'binary_sha256':sha(binary),'boundary':'Exact global Delta convention, supersymmetry covariance identity, and null-frame 45-component rank. Joint kernel on the actual constrained image is a separate gate.'}
write(out/'sealed_report.json',seal);write(out/'progress.json',{'state':'completed','modes':4});print(json.dumps({'sealed':True,'sha256':sha(out/'sealed_report.json')}),flush=True)
