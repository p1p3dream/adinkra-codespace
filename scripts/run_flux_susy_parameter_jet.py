#!/usr/bin/env python3
"""Validate all flux times supersymmetry-parameter derivative coefficients."""
import fcntl
import hashlib
import json
from pathlib import Path
import subprocess
import time
root = Path(__file__).resolve().parent.parent
out = root / 'results/flux_susy_parameter_jet_v1'
out.mkdir(exist_ok=True)
binary = out / 'probe'
source = root / 'cuda/flux_susy_parameter_jet.cu'
def sha(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()
def write(p, value):
    tmp = p.with_suffix(p.suffix + '.tmp')
    tmp.write_text(json.dumps(value, indent=2) + '\n')
    tmp.replace(p)
paths = [source, binary, Path(__file__).resolve()]
inputs = [root/name for name in (
 'results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin',
 'results/offshell_f2_fermion_ward_v1/device.json.bin',
 'results/covariant_gravitino_transformation_join_v1/device.json.bin',
)]
prior_path=root/'results/offshell_f2_fermion_ward_v1/sealed_report.json'
prior=json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
for path in inputs[:2]:
    if sha(path)!=prior['artifacts'][str(path.relative_to(root))]:
        raise ValueError('Input binding mismatch')
join_path=root/'results/covariant_gravitino_transformation_join_v1/validation_report.json'
join=json.loads(join_path.read_text())
if not join['passed'] or [s['mode'] for s in join['stages']]!=['memcheck','synccheck','device','replay']:
    raise ValueError('Missing transformation diagnostic')
for stage in join['stages']:
    if not stage['result']['covariant_ansatz_matches'] or sha(inputs[2])!=stage['payload_sha256']:
        raise ValueError('Covariant ansatz or payload mismatch')
paths.extend(inputs+[prior_path,join_path])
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
write(out / 'validation_report.json', {'passed': True, 'stages': stages, 'source_and_binary_hashes': bindings, 'flux_parameter_derivative_sector_verified': True, 'full_supersymmetric_cubic_verified': False, 'irreducibility_proved': False})
