#!/usr/bin/env python3
"""Validate exterior multiplicities adjacent to the minimal top trace."""
import fcntl
import hashlib
import json
from pathlib import Path
import subprocess
import time
root = Path(__file__).resolve().parent.parent
out = root / 'results/pure_spinor_top_trace_complex_v3'
out.mkdir(exist_ok=True)
binary = out / 'probe'
source = root / 'cuda/pure_spinor_top_trace_complex_v3.cu'
def sha(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()
def write(p, value):
    tmp = p.with_suffix(p.suffix + '.tmp')
    tmp.write_text(json.dumps(value, indent=2) + '\n')
    tmp.replace(p)
paths = [source, binary, Path(__file__).resolve()]
inputs = [root / 'results/pure_spinor_top_trace_slice_embeddings_v1/normal.json.bin']
prior_path = root / 'results/pure_spinor_top_trace_slice_embeddings_v1/sealed_report.json'
prior = json.loads(prior_path.read_text())
if not prior['passed'] or sha(inputs[0]) != prior['artifacts'][str(inputs[0].relative_to(root))]:
    raise ValueError('Prior receipt mismatch')
paths.extend(inputs + [prior_path])
paths.append(root / 'docs/adynkra-11d-pure-spinor-top-trace-contract-20260913.md')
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
for mode in ('memcheck', 'synccheck', 'normal', 'replay'):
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
    if not result['passed'] or result['irreducibility_proved'] or result['selector_bad'] or result['trace_denominator'] != 96 or result['trace_numerator'] != [-1,-1,0] or not result['invariant_trace_constructed'] or result['trace_normalization_joined'] or result['incoming_numerator'] != [-35,28,0] or result['incoming_denominator'] != 5 or not result['outgoing_coefficient'] or any(result[k] for k in ('bad','harmonic_bad','pair_bad','fit_bad','out_bad','trace_bad')):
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
write(out / 'validation_report.json', {'passed': True, 'stages': stages, 'source_and_binary_hashes': bindings, 'invariant_trace_constructed': True, 'general_trace_functional_constructed': False, 'source_trace_normalization_joined': False, 'irreducibility_proved': False})
