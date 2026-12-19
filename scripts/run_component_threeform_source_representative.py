#!/usr/bin/env python3
"""Check the restricted form descent and its source normalization."""
import fcntl
import hashlib
import json
from pathlib import Path
import subprocess
import time
root = Path(__file__).resolve().parent.parent
out = root / 'results/component_threeform_source_representative_v1'
out.mkdir(exist_ok=True)
binary = out / 'probe'
source = root / 'cuda/component_threeform_source_representative.cu'
def sha(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()
def write(p, value):
    tmp = p.with_suffix(p.suffix + '.tmp')
    tmp.write_text(json.dumps(value, indent=2) + '\n')
    tmp.replace(p)
paths = [source, binary, Path(__file__).resolve()]
inputs = []
for family in ('component_reducibility_closure_homotopy_v1', 'component_boson_closure_gauge_homotopy_v1'):
    folder = root / 'results' / family
    report = folder / 'validation_report.json'
    value = json.loads(report.read_text())
    payload = folder / 'device.json.bin'
    stage = next(x for x in value['stages'] if x['mode'] == 'device')
    if not value['passed'] or sha(payload) != stage['payload_sha256']:
        raise ValueError('Unvalidated input')
    paths.extend([report, payload])
    inputs.append(payload)
prior = root / 'results/finite_minimal_cyclic_source_comparison_v1/report.json'
if not json.loads(prior.read_text())['passed']:
    raise ValueError('Prior source comparison missing')
paths.append(prior)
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
    if not result['passed'] or result['nonlinear_interaction_verified'] or result['full_momentum_source_representative_expanded'] or result['nonzero'] != [0, 0, 0] or result['checks'] != [5808, 319440, 5749920]:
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
write(out / 'validation_report.json', {'passed': True, 'stages': stages, 'source_and_binary_hashes': bindings, 'constant_form_descent_verified': True, 'nonlinear_interaction_verified': False})
