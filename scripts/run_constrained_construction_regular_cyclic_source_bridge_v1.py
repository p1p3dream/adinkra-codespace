#!/usr/bin/env python3
"""Run and seal the exact regular cyclic source bridge."""
import fcntl
import hashlib
import json
import re
import subprocess
import time
from pathlib import Path

root=Path(__file__).resolve().parents[1]
out=root/'results/constrained_construction_regular_cyclic_source_bridge_v1'
out.mkdir(exist_ok=True)
binary=out/'probe'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def write(path,value):
    tmp=path.with_suffix(path.suffix+'.tmp');tmp.write_text(json.dumps(value,indent=2)+'\n');tmp.replace(path)

old_seal=root/'results/constrained_construction_charge_dual32_v1/sealed_report.json'
if sha(old_seal)!='3bdae8a7d446be4c9ddc9e77f3e15ec6cbb2972db9a75e74b936d4aea1cd3f9c':raise RuntimeError('old source55 seal drift')
old=json.loads(old_seal.read_text())
old_payload=root/'results/constrained_construction_charge_dual32_v1/normal.json.bin'
old_payload_digest=next(x['sha256'] for x in old['artifacts'] if x['path']==str(old_payload.relative_to(root)))
if sha(old_payload)!=old_payload_digest:raise RuntimeError('old source55 payload drift')
gamma=root/'results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin'
if sha(gamma)!='330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b':raise RuntimeError('gamma drift')
source=root/'cuda/constrained_construction_regular_cyclic_source_bridge_v1.cu'
paths={source,Path(__file__).resolve(),old_seal,old_payload,gamma,
 root/'docs/constrained-construction-regular-cyclic-source-bridge-frozen-gate-20260913.md',
 root/'docs/constrained-construction-regular-cyclic-source-bridge-proof-20260913.md',
 root/'docs/constrained-construction-regular-cyclic-source-bridge-independent-audit-20260913.md',
 root/'docs/constrained-construction-new-graviton-theta28-source-bridge-correction-20260913.md',
 root/'src/eleven_dimensional_superderivative_normal_form.rs'}
theta28_seal=root/'results/constrained_construction_new_graviton_theta28_v1/sealed_report.json'
if sha(theta28_seal)!='0914fabef1d94c51093bc9e1476c714174ce73e131bb615c217a08c31f85c513':raise RuntimeError('theta28 seal drift')
theta28_payload=root/'results/constrained_construction_new_graviton_theta28_v1/normal.json.bin'
theta28=json.loads(theta28_seal.read_text())
theta28_digest=next(x['sha256'] for x in theta28['artifacts'] if x['path']==str(theta28_payload.relative_to(root)))
if sha(theta28_payload)!=theta28_digest:raise RuntimeError('theta28 payload drift')
paths.update((theta28_seal,theta28_payload))
seen=set()
def bind(p):
    if p in seen:return
    seen.add(p);paths.add(p)
    for name in re.findall(r'^#include "([^"]+)"',p.read_text(),re.M):bind(p.parent/name)
bind(source)
records=[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(paths)]
write(out/'input_bindings.json',records)
expected={'passed':True,'bad':0,'C_inverse_checks':1024,'source_intertwiner_checks':56320,'dual_gamma_intertwiner_checks':11264,'metric_congruence_checks':11264,'historical_momentum_checks':11264,'K_transport_checks':56320,'source_trace_checks':55,'historical_extD_checks':512,'cyclic_Q_checks':512,'cyclic_D_checks':512,'cyclic_even_F_checks':1024,'corrected_witness_checks':4,'corrected_theta28_mask':3170861055,'corrected_theta28_coefficient_num':1,'corrected_theta28_coefficient_den':6144,'corrected_theta28_boost':1,'same_physical_momentum':True,'historical_p_old_rule':'p_old=-T p','complete_source_bridge_proved':True,'all_even_D_polynomials_intertwined':True,'exterior_2pow32_expanded':False,'irreducibility_proved':False}
stages=[];baseline=None
for mode in ('memcheck','synccheck','normal','replay'):
    report,log=out/(mode+'.json'),out/(mode+'.log')
    if report.exists() or log.exists():raise RuntimeError('refusing overwrite')
    cmd=[str(binary),str(gamma),str(old_payload),str(report)]
    if mode in ('memcheck','synccheck'):cmd=['/usr/local/cuda/bin/compute-sanitizer','--tool',mode,'--error-exitcode','99',*cmd]
    write(out/'progress.json',{'state':'waiting_for_gpu_lock','mode':mode,'completed':stages})
    with (root/'results/scalar_source_certificate_queue/queue.lock').open('w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        write(out/'progress.json',{'state':'running','mode':mode,'completed':stages})
        start=time.monotonic()
        with log.open('w') as stream:subprocess.run(cmd,cwd=root,stdout=stream,stderr=subprocess.STDOUT,check=True)
    value=json.loads(report.read_text())
    controls=value.pop('negative_controls',0)
    if value!=expected or controls<=0:raise RuntimeError('result or negative control mismatch')
    if mode in ('memcheck','synccheck') and 'ERROR SUMMARY: 0 errors' not in log.read_text():raise RuntimeError('missing sanitizer marker')
    payload=Path(str(report)+'.bin');current=(value,controls,sha(payload))
    if baseline is None:baseline=current
    elif current!=baseline:raise RuntimeError('replay drift')
    stages.append({'mode':mode,'wall_seconds':time.monotonic()-start,'report_sha256':sha(report),'log_sha256':sha(log),'payload_sha256':current[2]})
    write(out/'progress.json',{'state':'stage_passed','completed':stages})
    print(json.dumps(stages[-1]),flush=True)
if records!=[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(paths)]:raise RuntimeError('input drift')
write(out/'validation_report.json',{'schema':'constrained-construction-regular-cyclic-source-bridge-validation-v1','passed':True,'stages':stages,'source_and_binary_hashes':{r['path']:r['sha256'] for r in records},'negative_controls':baseline[1],**expected})
artifacts=[]
for p in sorted(out.iterdir()):
    if p.name not in ('probe','run.log','progress.json','sealed_report.json'):artifacts.append({'path':str(p.relative_to(root)),'sha256':sha(p)})
seal={'schema':'constrained-construction-regular-cyclic-source-bridge-v1','passed':True,'prior_seal_sha256':sha(old_seal),'inputs':records,'artifacts':artifacts,'binary_sha256':sha(binary),'boundary':'Exact same-physical-momentum 32-label, 55-source-generator, historical extD, cyclic Q, and all-even-F bridge. No new constraint solution or irreducibility claim.'}
write(out/'sealed_report.json',seal)
write(out/'progress.json',{'state':'completed','modes':4})
print(json.dumps({'sealed':True,'sha256':sha(out/'sealed_report.json')}),flush=True)
