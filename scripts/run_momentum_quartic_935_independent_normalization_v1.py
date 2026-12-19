#!/usr/bin/env python3
"""Run and seal the independent normalization gate for the quartic 935 join."""
import fcntl,hashlib,json,re,subprocess,time
from pathlib import Path
root=Path(__file__).resolve().parents[1]
out=root/'results/momentum_quartic_935_independent_normalization_v1';out.mkdir(exist_ok=True)
binary=out/'probe';source=root/'cuda/momentum_quartic_935_independent_normalization_v1.cu'
source_payload=root/'results/momentum_quartic_935_source_action_gpu_v2/normal.json.bin'
scalar_payload=root/'results/momentum_quartic_scalar_seed_v1/device.json.bin'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def write(p,v):
    q=p.with_suffix(p.suffix+'.tmp');q.write_text(json.dumps(v,indent=2)+'\n');q.replace(p)
fixed={
 root/'results/momentum_quartic_935_source_action_gpu_v2/sealed_report.json':'e5e326ee8f2004d8966b4396c9ab72ba471197a13ba055e9cda69a36c1a666e0',
 source_payload:'7f9dc55bf0dd6d1aa75b8d04e5a85d6fb85dcecc7c977d29351bb725bbf2d930',
 root/'results/momentum_quartic_scalar_seed_v1/validation_report.json':'53d330ee6f70200e46f12d1e8f58c9752cd468385185f736feb2b2a151ae2a97',
 scalar_payload:'d43090ac2d0bbdebe513b932ed9ac53acbdb61694ac932244f959d0683aa212c',
 root/'results/smaller_graviton_two_constraints_v1/sealed_report.json':'ad555d0c2c5cd212ac8d52f57ad95a82abb58ab30bedf33982aa77b575d67b78',
 root/'results/graviton_repair_target_seeds_v1/sealed_report.json':'5df6a9fc11ede5946b76706a2095b3473609a0671a4ee74bf5a36b0acade12bc',
 root/'docs/adynkra-11d-graviton-repair-target-seeds-proof-20260913.md':'ed58aaa5a198a2fc610ef1c93aa8527420254ecdef2771f57f0ab3954305fd9f',
 root/'docs/constrained-construction-momentum-quartic-935-source-target-frozen-gate-20260913.md':'dc4fa7032ad7bfae2aeedc43c4ed9dd62ebae02a183e0fc0853e76f06c5221e3',
 root/'docs/constrained-construction-momentum-quartic-935-independent-normalization-contract-20260914.md':'f9915f8e7f8f52b4b85a004614d2c60901f1ca97ae589fc6cbc10a079cdcb618',
}
for p,d in fixed.items():
    if sha(p)!=d:raise RuntimeError(f'input drift: {p}')
paths={source,Path(__file__).resolve(),*fixed}
def bind(p):
    for name in re.findall(r'^#include "([^"]+)"',p.read_text(),re.M):
        q=p.parent/name
        if q not in paths:paths.add(q);bind(q)
bind(source)
records=[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(paths)]
write(out/'input_bindings.json',records)
expected={
 'passed':True,'bad':0,'highest_kernel_rank':221,'highest_weight_columns':222,
 'source_stf_nnz':21,'source_stf_max_abs':12,'source_trace_checks':66,
 'independent_highest_nnz':198,'independent_highest_max_abs':7,
 'target_raising_checks':464,'independent_scalar_nnz':13520,
 'independent_scalar_max_abs':90,'reference_route_checks':27640,
 'trace_mutation_checks':66,'scalar_mutation_checks':27640,
 'sign_mutation_checks':27640,'trace_mutation_detected':True,
 'scalar_mutation_detected':True,'sign_mutation_detected':True,
 'reads_ID5_coefficients':False,'reads_SCALP4S1_only_for_final_comparison':True,
 'source_target_joined':False,
}
stages=[];baseline=None
for mode in ('memcheck','synccheck','normal','replay'):
    report,log=out/(mode+'.json'),out/(mode+'.log')
    if report.exists() or log.exists():raise RuntimeError('refusing overwrite')
    cmd=[str(binary),str(source_payload),str(scalar_payload),str(report)]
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
    if mode in ('memcheck','synccheck') and 'ERROR SUMMARY: 0 errors' not in log.read_text():
        raise RuntimeError('missing sanitizer marker')
    payload=Path(str(report)+'.bin');current=(value,sha(payload))
    if baseline is None:baseline=current
    elif current!=baseline:raise RuntimeError('replay drift')
    stages.append({'mode':mode,'wall_seconds':time.monotonic()-start,
      'report_sha256':sha(report),'log_sha256':sha(log),'payload_sha256':current[1]})
    write(out/'progress.json',{'state':'stage_passed','completed':stages})
    print(json.dumps(stages[-1]),flush=True)
if records!=[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(paths)]:
    raise RuntimeError('input drift during run')
write(out/'validation_report.json',{
 'schema':'momentum-quartic-935-independent-normalization-validation-v1','passed':True,
 'stages':stages,'source_and_dependency_hashes':{r['path']:r['sha256'] for r in records},
 'source_pin':'primitive(q^2+26*q*z^2+65*z^4)','target_route':'direct 222-column raising kernel, four compact descents, then Casimir factors (C-20)(C-48)',
 **expected})
artifacts=[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(out.iterdir())
           if p.name not in ('probe','run.log','progress.json','sealed_report.json')]
seal={'schema':'momentum-quartic-935-independent-normalization-v1','passed':True,
 'inputs':records,'artifacts':artifacts,'binary_sha256':sha(binary),
 'payload_sha256':baseline[1],
 'boundary':'Exact source STF trace pin and independently constructed degree-8 (40000) target normalization. ID-5 coefficients are not read by the construction route. SCALP4S1 is used only for the final full-coordinate comparison. This opens but does not execute the 935 by 935 join.'}
write(out/'sealed_report.json',seal);write(out/'progress.json',{'state':'completed','modes':4})
print(json.dumps({'sealed':True,'sha256':sha(out/'sealed_report.json')}),flush=True)
