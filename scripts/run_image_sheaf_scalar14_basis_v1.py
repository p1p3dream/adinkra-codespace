#!/usr/bin/env python3
"""Four-mode validation of the bounded physical invariant basis."""
import fcntl, hashlib, json, subprocess, time
from pathlib import Path
root=Path(__file__).resolve().parent.parent
out=root/'results/image_sheaf_scalar14_basis_v1';out.mkdir(exist_ok=True)
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def write(p,v):
    tmp=p.with_suffix(p.suffix+'.tmp');tmp.write_text(json.dumps(v,indent=2)+'\n');tmp.replace(p)
inputs=[root/'results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin',root/'results/physical_null_graviton_arrow_v1/device_report.json.bin']
expected=['9e93baf58e60ccd9b4e2be2eab2ca722a03c770dfabacb6619056ae901ce2044','b1d12e54191faa0c362d991ee6c985a5a30cd6d07c8dc99671567452957b3378']
for p,h in zip(inputs,expected):
    if sha(p)!=h:raise ValueError('Frozen input mismatch')
paths=[*inputs,Path(__file__).resolve(),root/'cuda/image_sheaf_scalar14_basis_v1.cu',out/'probe',root/'docs/constrained-construction-image-sheaf-socle-compression-contract-20260913.md']
for fam in ['h_spinor_1760_physical_join_v1','physical_null_graviton_arrow_v1','physical_spin9_covariance_v1','scalar_null_subquotient_v1']:
    p=root/'results'/fam/'report.json';v=json.loads(p.read_text())
    if not v['passed']:raise ValueError('Failed prior')
    paths.append(p)
    for a in v['sources']:
        p=root/a['path']
        if sha(p)!=a['sha256']:raise ValueError('Prior producer mismatch')
        paths.append(p)
paths+=[root/'results/fock_little_group_scalar_spectrum_v2/device.json',root/'cuda/fock_little_group_scalar_spectrum_v2.cu']
paths=list(dict.fromkeys(paths));bindings={str(p.relative_to(root)):sha(p) for p in paths}
seen=None;stages=[]
for mode in ['memcheck','synccheck','normal','replay']:
    report=out/(mode+'.json');log=out/(mode+'.log')
    if report.exists() or log.exists():raise ValueError('Refusing stage overwrite')
    cmd=[str(out/'probe'),*map(str,inputs),str(report)]
    if mode in ['memcheck','synccheck']:cmd=['/usr/local/cuda/bin/compute-sanitizer','--tool',mode,'--error-exitcode','99',*cmd]
    write(out/'progress.json',{'state':'waiting_for_gpu_lock','mode':mode,'completed':stages})
    with (root/'results/scalar_source_certificate_queue/queue.lock').open('w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        write(out/'progress.json',{'state':'running','mode':mode,'completed':stages});start=time.monotonic()
        with log.open('w') as stream:subprocess.run(cmd,cwd=root,stdout=stream,stderr=subprocess.STDOUT,check=True)
    r=json.loads(report.read_text())
    if not r['passed'] or r['rank']!=14 or r['join_gram_scale']!=4 or any(r[k] for k in ['invariance_residuals','gamma_residuals','projector_residuals','join_residuals','fock_physical_256_join_checked','operator_compression_computed','image_lattice_computed','socle_test_completed','irreducibility_proved']):raise ValueError('Result or scope failure')
    if mode in ['memcheck','synccheck'] and 'ERROR SUMMARY: 0 errors' not in log.read_text():raise ValueError('Missing sanitizer receipt')
    current=(r,sha(Path(str(report)+'.bin')))
    if seen is None:seen=current
    elif current!=seen:raise ValueError('Replay mismatch')
    stages.append({'mode':mode,'wall_seconds':time.monotonic()-start,'report_sha256':sha(report),'log_sha256':sha(log),'payload_sha256':current[1],'result':r})
    write(out/'progress.json',{'state':'stage_passed','completed':stages});print(json.dumps(stages[-1]),flush=True)
if bindings!={str(p.relative_to(root)):sha(p) for p in paths}:raise ValueError('Changed input')
write(out/'validation_report.json',{'passed':True,'stages':stages,'source_and_binary_hashes':bindings,'fock_physical_256_join_checked':False,'operator_compression_computed':False,'image_lattice_computed':False,'socle_test_completed':False})
