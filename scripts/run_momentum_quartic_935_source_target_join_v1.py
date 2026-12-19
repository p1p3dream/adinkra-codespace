#!/usr/bin/env python3
"""Run and seal the exact factorized quartic 935 source-target join."""
import fcntl,hashlib,json,re,subprocess,time
from pathlib import Path
root=Path(__file__).resolve().parents[1]
out=root/'results/momentum_quartic_935_source_target_join_v1';out.mkdir(exist_ok=True)
binary=out/'probe';source=root/'cuda/momentum_quartic_935_source_target_join_v1.cu'
source_payload=root/'results/momentum_quartic_935_source_action_gpu_v2/normal.json.bin'
transport_payload=root/'results/momentum_quartic_935_target_transport_v2/normal.json.bin'
normalization_payload=root/'results/momentum_quartic_935_independent_normalization_v1/normal.json.bin'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def write(p,v):q=p.with_suffix(p.suffix+'.tmp');q.write_text(json.dumps(v,indent=2)+'\n');q.replace(p)
fixed={
 root/'results/momentum_quartic_935_source_action_gpu_v2/sealed_report.json':'e5e326ee8f2004d8966b4396c9ab72ba471197a13ba055e9cda69a36c1a666e0',
 source_payload:'7f9dc55bf0dd6d1aa75b8d04e5a85d6fb85dcecc7c977d29351bb725bbf2d930',
 root/'results/momentum_quartic_935_target_transport_v2/sealed_report.json':'b0ee9dfa7bbd0a17e626a9a0b14b85ab3cb24fffe9b7b3c4a051a7a2673e596d',
 transport_payload:'b92510d471176cce0f20c4d2e81a84fce77d05a0332ebe2cf60931ec847e9840',
 root/'results/momentum_quartic_935_independent_normalization_v1/sealed_report.json':'908e8098ff785ebcd5335f345411ab346e8284381d5528446044e27344d39b3c',
 normalization_payload:'d6d8a177c27739500dfcc6a1128df6dea169952b2c630c43293dd08c0185eb7c',
 root/'results/constrained_construction_regular_cyclic_source_bridge_v1/sealed_report.json':'f60e0f05db0da65bf9e6258778984b26fc293addbbe5a6f27c8e5803505d64c4',
 root/'results/graviton_repair_target_seeds_v1/sealed_report.json':'5df6a9fc11ede5946b76706a2095b3473609a0671a4ee74bf5a36b0acade12bc',
 root/'docs/adynkra-11d-graviton-repair-target-seeds-proof-20260913.md':'ed58aaa5a198a2fc610ef1c93aa8527420254ecdef2771f57f0ab3954305fd9f',
 root/'docs/constrained-construction-momentum-quartic-935-source-target-frozen-gate-20260913.md':'dc4fa7032ad7bfae2aeedc43c4ed9dd62ebae02a183e0fc0853e76f06c5221e3',
 root/'docs/constrained-construction-momentum-quartic-935-independent-normalization-contract-20260914.md':'f9915f8e7f8f52b4b85a004614d2c60901f1ca97ae589fc6cbc10a079cdcb618',
 root/'docs/constrained-construction-momentum-quartic-935-source-target-join-proof-20260914.md':'ccf5b1e47331985ec1185c4fa2c7bde07877df80fdafbc9ec924387676dcdbbe',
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
expected={'passed':True,'bad':0,'source_raw_factor':4608,'target_raw_factor':768,
 'normalized_join_scalar':6,'join_rows':935,'join_columns':935,'join_nnz':935,
 'max_primary_depth':40,'source_factor_checks':1001,'target_factor_checks':27640,
 'seed_transport_checks':198,'path_tree_checks':935,
 'source_action_mutation_detected':True,'target_lowering_mutation_detected':True,
 'trace_mutation_checks':66,'trace_mutation_detected':True,
 'normalization_mutation_checks':55280,'scalar_mutation_detected':True,
 'sign_mutation_detected':True,'compressed_join':'6*I_935 in the shared primary PBW basis',
 'path_agreement':'exact highest-weight module isomorphism','dense_ambient_allocated':False,
 'source_target_joined':True}
stages=[];baseline=None
for mode in ('memcheck','synccheck','normal','replay'):
    report,log=out/(mode+'.json'),out/(mode+'.log')
    if report.exists() or log.exists():raise RuntimeError('refusing overwrite')
    cmd=[str(binary),str(source_payload),str(transport_payload),str(normalization_payload),str(report)]
    if mode in ('memcheck','synccheck'):
        cmd=['/usr/local/cuda/bin/compute-sanitizer','--tool',mode,'--error-exitcode','99',*cmd]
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
    stages.append({'mode':mode,'wall_seconds':time.monotonic()-start,'report_sha256':sha(report),'log_sha256':sha(log),'payload_sha256':current[1]})
    write(out/'progress.json',{'state':'stage_passed','completed':stages});print(json.dumps(stages[-1]),flush=True)
if records!=[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(paths)]:raise RuntimeError('input drift during run')
write(out/'validation_report.json',{'schema':'momentum-quartic-935-source-target-join-validation-v1','passed':True,'stages':stages,'source_and_dependency_hashes':{r['path']:r['sha256'] for r in records},'factorized_raw_map':'T*(6 I_935)*A^-1','path_agreement_proof':'unique isomorphism between the two identified irreducible highest-weight modules',**expected})
artifacts=[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(out.iterdir()) if p.name not in ('probe','run.log','progress.json','sealed_report.json')]
seal={'schema':'momentum-quartic-935-source-target-join-v1','passed':True,'inputs':records,'artifacts':artifacts,'binary_sha256':sha(binary),'payload_sha256':baseline[1],'boundary':'Exact factorized 935 by 935 source-target join, equal to 6 I in the shared primary PBW bases. No global B(D,p), presentation, origin, Tor, or free-resolution claim.'}
write(out/'sealed_report.json',seal);write(out/'progress.json',{'state':'completed','modes':4});print(json.dumps({'sealed':True,'sha256':sha(out/'sealed_report.json')}),flush=True)
