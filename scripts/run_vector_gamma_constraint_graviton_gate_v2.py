#!/usr/bin/env python3
"""Validate both graviton columns of the vector-parent gamma constraint."""
import fcntl
import hashlib
import json
from pathlib import Path
import subprocess
import time
root = Path(__file__).resolve().parent.parent
out = root / 'results/vector_gamma_constraint_graviton_gate_v2'
out.mkdir(exist_ok=True)
binary = out / 'probe'
source = root / 'cuda/vector_gamma_constraint_graviton_gate_v2.cu'
def sha(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()
def write(p, value):
    tmp = p.with_suffix(p.suffix + '.tmp')
    tmp.write_text(json.dumps(value, indent=2) + '\n')
    tmp.replace(p)
paths = [source, binary, Path(__file__).resolve()]
inputs = [root / 'data/eleven_dimensional_spinor_bridge/level16_10000_highest_weight_kernel.i16le', root / 'data/eleven_dimensional_spinor_bridge/level16_20000_highest_weight_kernel.i16le', root / 'results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin']
paths.extend(inputs)
prior_path = root / 'results/scalar_quartic_primitive_graviton_gate_v1/validation_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed'] or sha(inputs[2]) != prior['stages'][2]['payload_sha256']:
    raise ValueError('Canonical gamma premise mismatch')
paths.append(prior_path)
hist_path = root / 'results/scalar_quartic_graviton_weight_probe_v1/validation_report.json'
hist = json.loads(hist_path.read_text())
if not hist['passed'] or sha(inputs[1]) != hist['source_and_binary_hashes'][str(inputs[1].relative_to(root))]:
    raise ValueError('Graviton fixture mismatch')
paths.append(hist_path)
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
    if not result['passed'] or result['irreducibility_proved'] or result['unrestricted_vector_parents_excluded'] or result['gather_bad'] or not result['column_independence_witnesses']:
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
write(out / 'validation_report.json', {'passed': True, 'stages': stages, 'source_and_binary_hashes': bindings, 'two_column_leading_gate_verified': True, 'unrestricted_vector_parents_excluded': False, 'irreducibility_proved': False})
