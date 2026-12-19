#!/usr/bin/env python3
"""Run and seal the corrected source-D Lambda8 target transport export."""
import fcntl,hashlib,json,re,subprocess,time
from pathlib import Path
root=Path(__file__).resolve().parents[1]
out=root/'results/momentum_quartic_935_target_transport_v1';out.mkdir(exist_ok=True)
binary=out/'probe';source=root/'cuda/momentum_quartic_935_target_transport_v1.cu'
source_payload=root/'results/momentum_quartic_935_source_action_gpu_v2/normal.json.bin'
target_payload=root/'results/graviton_repair_target_seeds_v1/device.json.bin'
dual_payload=root/'results/constrained_construction_charge_dual32_v1/normal.json.bin'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def write(p,v):q=p.with_suffix(p.suffix+'.tmp');q.write_text(json.dumps(v,indent=2)+'\n');q.replace(p)
fixed={
 root/'results/momentum_quartic_935_source_action_gpu_v2/sealed_report.json':'e5e326ee8f2004d8966b4396c9ab72ba471197a13ba055e9cda69a36c1a666e0',
 source_payload:'7f9dc55bf0dd6d1aa75b8d04e5a85d6fb85dcecc7c977d29351bb725bbf2d930',
 root/'results/graviton_repair_target_seeds_v1/sealed_report.json':'5df6a9fc11ede5946b76706a2095b3473609a0671a4ee74bf5a36b0acade12bc',
 target_payload:'82d35901dc77cfda838a914874f757d88ba40cca61fe282415cb4aee8707c025',
 root/'results/constrained_construction_charge_dual32_v1/sealed_report.json':'3bdae8a7d446be4c9ddc9e77f3e15ec6cbb2972db9a75e74b936d4aea1cd3f9c',
 dual_payload:'d10f0f88760951c7a9a027794472e9b77c5ea442beb04bbf48d3e86d481d60bb',
 root/'results/constrained_construction_regular_cyclic_source_bridge_v1/sealed_report.json':'f60e0f05db0da65bf9e6258778984b26fc293addbbe5a6f27c8e5803505d64c4',
 root/'docs/constrained-construction-momentum-quartic-935-source-target-frozen-gate-20260913.md':'dc4fa7032ad7bfae2aeedc43c4ed9dd62ebae02a183e0fc0853e76f06c5221e3',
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
expected={'passed':True,'bad':0,'C_literal_checks':1024,'source_rank_prime_1000000007':935,'source_rank_prime_1000000009':935,'primary_paths':935,'alternate_edge_paths':4675,'max_primary_depth':40,'single_particle_action_checks':320,'primary_path_transport_checks':29920,'alternate_path_transport_checks':149600,'transported_seed_terms':198,'transported_seed_max_abs':7,'simple_action_max_abs':7,'seed_simple_action_route_checks':10,'corrected_highest_checks':5,'negative_controls':4,'source_D_action':'rho_D=Lambda8(C) rho_formal Lambda8(C)^-1','simple_action_coefficient_bound':56,'primary_descendant_strict_bit_bound':123,'alternate_descendant_strict_bit_bound':126,'dense_ambient_allocated':False,'normalization_joined':False,'source_target_joined':False}
stages=[];baseline=None
for mode in ('memcheck','synccheck','normal','replay'):
    report,log=out/(mode+'.json'),out/(mode+'.log')
    if report.exists() or log.exists():raise RuntimeError('refusing overwrite')
    cmd=[str(binary),str(source_payload),str(target_payload),str(dual_payload),str(report)]
    if mode in ('memcheck','synccheck'):cmd=['/usr/local/cuda/bin/compute-sanitizer','--tool',mode,'--error-exitcode','99',*cmd]
    write(out/'progress.json',{'state':'waiting_for_gpu_lock','mode':mode,'completed':stages})
    with (root/'results/scalar_source_certificate_queue/queue.lock').open('w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX);write(out/'progress.json',{'state':'running','mode':mode,'completed':stages});start=time.monotonic()
        with log.open('w') as stream:subprocess.run(cmd,cwd=root,stdout=stream,stderr=subprocess.STDOUT,check=True)
    value=json.loads(report.read_text())
    if value!=expected:raise RuntimeError(f'result mismatch: {value}')
    if mode in ('memcheck','synccheck') and 'ERROR SUMMARY: 0 errors' not in log.read_text():raise RuntimeError('missing sanitizer marker')
    payload=Path(str(report)+'.bin');current=(value,sha(payload))
    if baseline is None:baseline=current
    elif current!=baseline:raise RuntimeError('replay drift')
    stages.append({'mode':mode,'wall_seconds':time.monotonic()-start,'report_sha256':sha(report),'log_sha256':sha(log),'payload_sha256':current[1]});write(out/'progress.json',{'state':'stage_passed','completed':stages});print(json.dumps(stages[-1]),flush=True)
if records!=[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(paths)]:raise RuntimeError('input drift during run')
write(out/'validation_report.json',{'schema':'momentum-quartic-935-target-transport-validation-v1','passed':True,'stages':stages,'source_and_dependency_hashes':{r['path']:r['sha256'] for r in records},**expected})
artifacts=[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(out.iterdir()) if p.name not in ('probe','run.log','progress.json','sealed_report.json')]
seal={'schema':'momentum-quartic-935-target-transport-v1','passed':True,'inputs':records,'artifacts':artifacts,'binary_sha256':sha(binary),'payload_sha256':baseline[1],'boundary':'Exact corrected source-D action, Lambda8(C) transport, 935 primary paths, and all 4,675 one-step path extensions. No normalization join, coefficient tensor, presentation, or irreducibility claim.'}
write(out/'sealed_report.json',seal);write(out/'progress.json',{'state':'completed','modes':4});print(json.dumps({'sealed':True,'sha256':sha(out/'sealed_report.json')}),flush=True)
