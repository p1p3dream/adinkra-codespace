#!/usr/bin/env python3
"""Validate a complete invariant evaluation minor and join actual residual rows."""
import fcntl
import hashlib
import json
from pathlib import Path
import subprocess
import time
root = Path(__file__).resolve().parent.parent
out = root / 'results/five_fermion_invariant_minor_v1'
out.mkdir(exist_ok=True)
binary = out / 'probe'
source = root / 'cuda/five_fermion_invariant_minor_v1.cu'
def sha(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()
def write(p, value):
    tmp = p.with_suffix(p.suffix + '.tmp')
    tmp.write_text(json.dumps(value, indent=2) + '\n')
    tmp.replace(p)
paths = [source, binary, Path(__file__).resolve()]
inputs = [root/'results/five_fermion_invariant_basis_v4/device.json.bin',root/'results/five_fermion_noether_pilot_v3/device.json.bin']
prior_path = root/'results/five_fermion_noether_inventory_v1/sealed_report.json'
prior=json.loads(prior_path.read_text())
if not prior['passed'] or prior['scalar_invariant_dimension']!=214:raise ValueError('Missing dimension bound')
paths.append(prior_path)
for path in inputs:
    report=path.parent/'validation_report.json'
    value=json.loads(report.read_text())
    if not value['passed'] or [s['mode'] for s in value['stages']]!=['memcheck','synccheck','device','replay']:raise ValueError('Incomplete input validation')
    digest=sha(path)
    if any(s['payload_sha256']!=digest for s in value['stages']):raise ValueError('Input hash mismatch')
    paths.extend([path,report])
if not json.loads((inputs[0].parent/'device.json').read_text())['full_214_dimensional_basis_found']:raise ValueError('Complete basis not yet found')
seen = set()
def visit(p):
    if p in seen:
        return
    seen.add(p)
    paths.append(p)
    for line in p.read_text().splitlines():
        if line.startswith('#include "'):
            visit(p.parent / line.split('"')[1])
visit(source)
bindings = {str(p.relative_to(root)): sha(p) for p in paths}
stages = []
baseline = None
for mode in ('memcheck', 'synccheck', 'device', 'replay'):
    report, log = out / (mode + '.json'), out / (mode + '.log')
    if report.exists() or log.exists():
        raise ValueError('Refusing to overwrite stage')
    cmd = [str(binary), *map(str, inputs), str(report)]
    if mode in ('memcheck', 'synccheck'):
        cmd = ['/usr/local/cuda/bin/compute-sanitizer', '--tool', mode, '--error-exitcode', '99', *cmd]
    write(out / 'progress.json', {'state': 'waiting_for_gpu_lock', 'mode': mode, 'completed': stages})
    with (root / 'results/scalar_source_certificate_queue/queue.lock').open('w') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        write(out / 'progress.json', {'state': 'running', 'mode': mode, 'completed': stages})
        start = time.monotonic()
        with log.open('w') as stream:
            subprocess.run(cmd, check=True, cwd=root, stdout=stream, stderr=subprocess.STDOUT)
    result = json.loads(report.read_text())
    if not result['passed'] or result['irreducibility_proved'] or result['bad']:
        raise ValueError('Invalid result or scope')
    if mode in ('memcheck', 'synccheck') and 'ERROR SUMMARY: 0 errors' not in log.read_text():
        raise ValueError('Missing sanitizer receipt')
    payload = Path(str(report) + '.bin')
    current = result, sha(payload)
    if baseline is None:
        baseline = current
    elif current != baseline:
        raise ValueError('Replay mismatch')
    stages.append({'mode': mode, 'wall_seconds': time.monotonic()-start, 'report_sha256': sha(report), 'log_sha256': sha(log), 'payload_sha256': current[1], 'result': result})
    write(out / 'progress.json', {'state': 'stage_passed', 'completed': stages})
    print(json.dumps(stages[-1]), flush=True)
if bindings != {str(p.relative_to(root)): sha(p) for p in paths}:
    raise ValueError('Producer changed')
write(out / 'validation_report.json', {'passed': True, 'stages': stages, 'source_and_binary_hashes': bindings, 'complete_evaluation_minor_and_residual_join_verified': True, 'global_five_fermion_identity_requires_written_covariance_proof': True, 'irreducibility_proved': False})
