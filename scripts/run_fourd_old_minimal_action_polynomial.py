#!/usr/bin/env python3
"""Full coefficient comparison of old-minimal action and Euler Hessians."""
import fcntl
import hashlib
import json
from pathlib import Path
import subprocess
import time


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


root = Path(__file__).resolve().parent.parent
out = root / 'results/fourd_old_minimal_action_polynomial_v1'
source = root / 'cuda/fourd_old_minimal_action_polynomial.cu'
binary = out / 'probe'
euler_input = root / 'results/fourd_old_minimal_polynomial_probe_v1/device.json.bin'
paths = [source, binary, Path(__file__).resolve(), root / 'cuda/fourd_old_minimal_polynomial_probe.cu', euler_input]
hashes = {str(p.relative_to(root)): sha(p) for p in paths}
baseline = None
stages = []
with (root / 'results/scalar_source_certificate_queue/queue.lock').open('w') as lock:
    fcntl.flock(lock, fcntl.LOCK_EX)
    for mode in ('memcheck', 'synccheck', 'device', 'replay'):
        report, log = out / f'{mode}.json', out / f'{mode}.log'
        if report.exists() or log.exists():
            raise ValueError('Refusing to overwrite a prior stage')
        command = [str(binary), str(euler_input), str(report)]
        if mode in ('memcheck', 'synccheck'):
            command = ['/usr/local/cuda/bin/compute-sanitizer', '--tool', mode,
                       '--error-exitcode', '99', *command]
        start = time.monotonic()
        with log.open('w') as stream:
            subprocess.run(command, check=True, cwd=root, stdout=stream, stderr=subprocess.STDOUT)
        value = json.loads(report.read_text())
        if not value['passed'] or value['Hessian_coefficient_checks'] != 5760000:
            raise ValueError('Incomplete action-Hessian coefficient check')
        if mode in ('memcheck', 'synccheck') and 'ERROR SUMMARY: 0 errors' not in log.read_text():
            raise ValueError('Missing sanitizer receipt')
        current = (value, sha(Path(str(report) + '.bin')))
        if baseline is None:
            baseline = current
        elif current != baseline:
            raise ValueError('Replay mismatch')
        stages.append({'mode': mode, 'wall_seconds': time.monotonic() - start,
                       'report_sha256': sha(report), 'log_sha256': sha(log),
                       'payload_sha256': current[1]})
        print(json.dumps(stages[-1]), flush=True)
if hashes != {str(p.relative_to(root)): sha(p) for p in paths}:
    raise ValueError('Source or binary drift')
(out / 'validation_report.json').write_text(json.dumps({
    'passed': True, 'prototype_only': True, 'new_suite_sealed': False,
    'source_and_binary_hashes': hashes, 'stages': stages,
    'boundary': 'Polynomial action-to-Euler Hessian comparison in 4D only. Full adynkrafield coordinate join and 11D equation remain unverified.',
}, indent=2) + '\n')
