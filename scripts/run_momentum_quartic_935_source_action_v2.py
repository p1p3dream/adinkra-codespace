#!/usr/bin/env python3
"""Run and seal the exact GPU harmonic-quartic source action export."""
import fcntl
import hashlib
import json
import subprocess
import time
from pathlib import Path

root=Path(__file__).resolve().parents[1]
out=root/'results/momentum_quartic_935_source_action_gpu_v2'
out.mkdir(exist_ok=True)
binary=out/'probe'
source=root/'cuda/momentum_quartic_935_source_action_v2.cu'
proposal=root/'results/momentum_quartic_935_source_action_v1/source_action.bin'
proposal_report=root/'results/momentum_quartic_935_source_action_v1/report.json'
proposal_exporter=root/'scripts/export_momentum_quartic_935_source_action_v1.py'
reference=root/'src/eleven_dimensional_second_momentum_remaining_recouplings.rs'
contract=root/'docs/constrained-construction-momentum-quartic-935-source-target-frozen-gate-20260913.md'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def write(path,value):
    tmp=path.with_suffix(path.suffix+'.tmp');tmp.write_text(json.dumps(value,indent=2)+'\n');tmp.replace(path)

expected_hashes={
    proposal:'7f9dc55bf0dd6d1aa75b8d04e5a85d6fb85dcecc7c977d29351bb725bbf2d930',
    proposal_report:'efd066d9970e2f1ed49494e096e1a0001b5ca220b71e56aa61e7a6faa1437732',
    proposal_exporter:'53bf81b9e7de628aa4acc044b7d8a73a219cca943a6d2fd951a45337db930f6f',
    reference:'5ad56c0c2f1e74598f914f20e2219e8d872791ea2cd53f076a955c5d4ae1ff27',
    contract:'dc4fa7032ad7bfae2aeedc43c4ed9dd62ebae02a183e0fc0853e76f06c5221e3',
}
for path,digest in expected_hashes.items():
    if sha(path)!=digest:raise RuntimeError(f'input drift: {path}')
paths=[source,Path(__file__).resolve(),*expected_hashes]
records=[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(paths)]
write(out/'input_bindings.json',records)
expected={
    'passed':True,'bad':0,'source_raw_dimension':1001,'trace_target_dimension':66,
    'harmonic_kernel_dimension':935,'action_nnz':[572]*10,
    'action_max_abs':[4,4,4,4,8,4,4,4,4,8],
    'trace_nnz':396,'trace_max_abs':12,'trace_rank_prime_1000000007':66,
    'trace_rank_prime_1000000009':66,'vector_metric_invariance_checks':1210,
    'trace_equivariance_checks':10010,'chevalley_commutator_checks':25025,
    'serre_vector_checks':440,'serre_checks':40040,'negative_controls':2,
    'gpu_scientific_arithmetic':True,'source_target_joined':False,
    'target_action_available':False,'corrected_source_D_transport_available':False,
}
stages=[];baseline=None
for mode in ('memcheck','synccheck','normal','replay'):
    report,log=out/(mode+'.json'),out/(mode+'.log')
    if report.exists() or log.exists():raise RuntimeError('refusing overwrite')
    cmd=[str(binary),str(report)]
    if mode in ('memcheck','synccheck'):
        cmd=['/usr/local/cuda/bin/compute-sanitizer','--tool',mode,'--error-exitcode','99',*cmd]
    write(out/'progress.json',{'state':'waiting_for_gpu_lock','mode':mode,'completed':stages})
    with (root/'results/scalar_source_certificate_queue/queue.lock').open('w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        write(out/'progress.json',{'state':'running','mode':mode,'completed':stages})
        start=time.monotonic()
        with log.open('w') as stream:subprocess.run(cmd,cwd=root,stdout=stream,stderr=subprocess.STDOUT,check=True)
    value=json.loads(report.read_text())
    if value!=expected:raise RuntimeError(f'result mismatch: {value}')
    if mode in ('memcheck','synccheck') and 'ERROR SUMMARY: 0 errors' not in log.read_text():raise RuntimeError('missing sanitizer marker')
    payload=Path(str(report)+'.bin');digest=sha(payload)
    if digest!=expected_hashes[proposal]:raise RuntimeError('GPU payload differs from independent Python proposal')
    current=(value,digest)
    if baseline is None:baseline=current
    elif current!=baseline:raise RuntimeError('replay drift')
    stages.append({'mode':mode,'wall_seconds':time.monotonic()-start,'report_sha256':sha(report),'log_sha256':sha(log),'payload_sha256':digest})
    write(out/'progress.json',{'state':'stage_passed','completed':stages})
    print(json.dumps(stages[-1]),flush=True)
if records!=[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(paths)]:raise RuntimeError('input drift during run')
write(out/'validation_report.json',{'schema':'momentum-quartic-935-source-action-gpu-validation-v2','passed':True,'stages':stages,'source_and_control_hashes':{r['path']:r['sha256'] for r in records},'python_proposal_payload_match':True,**expected})
artifacts=[]
for path in sorted(out.iterdir()):
    if path.name not in ('probe','run.log','progress.json','sealed_report.json'):
        artifacts.append({'path':str(path.relative_to(root)),'sha256':sha(path)})
seal={'schema':'momentum-quartic-935-source-action-gpu-v2','passed':True,'inputs':records,'artifacts':artifacts,'binary_sha256':sha(binary),'python_proposal_payload_match':True,'payload_sha256':expected_hashes[proposal],'boundary':'Exact GPU Sym^4(V) Chevalley action and harmonic trace export only. No target action, 935 source-target join, coefficient tensor, presentation, or irreducibility claim.'}
write(out/'sealed_report.json',seal);write(out/'progress.json',{'state':'completed','modes':4})
print(json.dumps({'sealed':True,'sha256':sha(out/'sealed_report.json')}),flush=True)
