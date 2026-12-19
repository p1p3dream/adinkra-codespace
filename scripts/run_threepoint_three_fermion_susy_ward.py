#!/usr/bin/env python3
"""Validate all physical three-fermion cubic supersymmetry rows."""
import fcntl
import hashlib
import json
from pathlib import Path
import subprocess
import time
root = Path(__file__).resolve().parent.parent
out = root / 'results/threepoint_three_fermion_susy_ward_v1'
out.mkdir(exist_ok=True)
binary = out / 'probe'
source = root / 'cuda/threepoint_three_fermion_susy_ward.cu'
def sha(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()
def write(p, value):
    tmp = p.with_suffix(p.suffix + '.tmp')
    tmp.write_text(json.dumps(value, indent=2) + '\n')
    tmp.replace(p)
paths = [source, binary, Path(__file__).resolve()]
inputs = [root / name for name in (
 'results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin',
 'results/physical_null_graviton_arrow_v1/device_report.json.bin',
 'results/threepoint_physical_frame_preflight_v1/device.json.bin',
 'results/threepoint_second_gravitino_frame_v1/device.json.bin',
 'results/component_susy_gauge_polynomial_v1/device.json.bin',
)]
prior_path = root / 'results/exterior_bridge_and_h_a_gravitino_susy_v1/report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed']:
    raise ValueError('Prior receipt missing')
for path in (inputs[0], inputs[1], inputs[2], inputs[4]):
    if sha(path) != prior['artifacts'][str(path.relative_to(root))]:
        raise ValueError('Input hash mismatch')
frame_path = root / 'results/threepoint_second_gravitino_frame_v1/validation_report.json'
frame = json.loads(frame_path.read_text())
if not frame['passed'] or [s['mode'] for s in frame['stages']] != ['memcheck','synccheck','device','replay']:
    raise ValueError('Second physical frame not complete')
for stage in frame['stages']:
    if sha(inputs[3]) != stage['payload_sha256']:
        raise ValueError('Frame payload mismatch')
paths.extend(inputs + [prior_path, frame_path])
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
write(out / 'validation_report.json', {'passed': True, 'stages': stages, 'source_and_binary_hashes': bindings, 'complete_three_fermion_cubic_Ward_verified': True, 'full_supersymmetric_cubic_verified': False, 'irreducibility_proved': False})
