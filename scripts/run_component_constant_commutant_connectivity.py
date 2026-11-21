#!/usr/bin/env python3
"""Validate nonzero coefficient witnesses for a bounded constant commutant."""
import fcntl
import hashlib
import json
from pathlib import Path
import subprocess
import time
root = Path(__file__).resolve().parent.parent
out = root / 'results/component_constant_commutant_connectivity_v1'
out.mkdir(exist_ok=True)
binary = out / 'probe'
source = root / 'cuda/component_constant_commutant_connectivity.cu'
def sha(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()
def write(p, value):
    tmp = p.with_suffix(p.suffix + '.tmp')
    tmp.write_text(json.dumps(value, indent=2) + '\n')
    tmp.replace(p)
paths = [source, binary, Path(__file__).resolve()]
inputs = [root / 'results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin',
          root / 'results/component_susy_euler_polynomial_v1/device.json.bin',
          root / 'results/component_susy_gauge_polynomial_v1/device.json.bin']
for family, payload in zip(('component_susy_euler_polynomial_v1', 'component_susy_gauge_polynomial_v1'), inputs[1:]):
    report = root / 'results' / family / 'validation_report.json'
    value = json.loads(report.read_text())
    stage = next(x for x in value['stages'] if x['mode'] == 'device')
    if not value['passed'] or sha(payload) != stage['payload_sha256']:
        raise ValueError('Unvalidated input')
    paths.append(report)
paths.extend(inputs)
prior = root / 'results/component_cyclic_curved_lift_v1/report.json'
if not json.loads(prior.read_text())['passed']:
    raise ValueError('Prior curved lift not validated')
paths.append(prior)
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
    if not result['passed'] or result['source_pairing_transport_proved'] or result['unrestricted_endomorphism_algebra_computed'] or result['irreducibility_proved'] or result['deleted_edge_controls'] != 19 or result['components'] != 1:
        raise ValueError('Invalid benchmark result or scope')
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
write(out / 'validation_report.json', {'passed': True, 'stages': stages, 'source_and_binary_hashes': bindings, 'bounded_constant_commutant_witnesses_verified': True, 'source_pairing_transport_proved': False, 'irreducibility_proved': False})
