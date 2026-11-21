#!/usr/bin/env python3
"""Validate the complete declared h,A,psi cubic supersymmetry Ward sector."""
import fcntl
import hashlib
import json
from pathlib import Path
import subprocess
import time
root = Path(__file__).resolve().parent.parent
out = root / 'results/threepoint_h_a_gravitino_susy_ward_v1'
out.mkdir(exist_ok=True)
binary = out / 'probe'
source = root / 'cuda/threepoint_h_a_gravitino_susy_ward.cu'
def sha(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()
def write(p, value):
    tmp = p.with_suffix(p.suffix + '.tmp')
    tmp.write_text(json.dumps(value, indent=2) + '\n')
    tmp.replace(p)
paths = [source, binary, Path(__file__).resolve()]
inputs = [root / 'results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin', root / 'results/threepoint_physical_frame_preflight_v1/device.json.bin', root / 'results/component_susy_gauge_polynomial_v1/device.json.bin']
expected = ['9e93baf58e60ccd9b4e2be2eab2ca722a03c770dfabacb6619056ae901ce2044', 'c8824ee114f664a4ef6c3408281321c87d18a50670b8db0be3be81fae6502da3', 'df9708491406e7dc6a6ba8849b1f0903a69002b7b30b7bc241bedaaae72f6600']
inputs.append(root / 'results/physical_null_graviton_arrow_v1/device_report.json.bin')
expected.append('b1d12e54191faa0c362d991ee6c985a5a30cd6d07c8dc99671567452957b3378')
for path, digest in zip(inputs, expected):
    if sha(path) != digest:
        raise ValueError('Physical frame input hash mismatch')
paths.extend(inputs)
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
    if not result['passed'] or result['irreducibility_proved'] or result['all_cubic_susy_sectors_verified'] or result['bad'] or result['independent_integer_dot_mismatches']:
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
write(out / 'validation_report.json', {'passed': True, 'stages': stages, 'source_and_binary_hashes': bindings, 'mixed_cubic_coefficient_diagnostic_verified': True, 'all_cubic_field_sectors_verified': False, 'irreducibility_proved': False})
