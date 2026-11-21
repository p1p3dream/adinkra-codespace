#!/usr/bin/env python3
"""Validate the exact joint four-X plus five-Y exterior kernel."""
import fcntl
import hashlib
import json
from pathlib import Path
import subprocess
import time

root = Path(__file__).resolve().parent.parent
out = root / 'results/vector_parent_mixed_kernel_v1'
out.mkdir(exist_ok=True)
binary = out / 'probe'
source = root / 'cuda/vector_parent_mixed_kernel.cu'
paths = {source, binary, Path(__file__).resolve(), root / 'cuda/common_parent_q2_dense_basis_cuda.cu'}
x_report = root / 'results/vector_parent_x_copies_v1/validation_report.json'
x_value = json.loads(x_report.read_text())
y_report = root / 'results/vector_parent_y_mixed_images_v1/validation_report.json'
y_value = json.loads(y_report.read_text())
if not x_value['passed'] or not y_value['passed'] or len(x_value['stages']) != 16 or len(y_value['stages']) != 4:
    raise ValueError('Incomplete input validation')
inputs = [y_report.parent / 'memcheck.json.bin']
labels = []
for stage in x_value['stages']:
    if stage['mode'] != 'memcheck':
        continue
    label, copy = stage['source'], stage['copy']
    payload = x_report.parent / f'{label}_copy{copy}_memcheck.json.bin'
    with payload.open('rb') as f:
        if hashlib.file_digest(f, 'sha256').hexdigest() != stage['payload_sha256']:
            raise ValueError('Changed X input')
    inputs.append(payload)
    labels.append([label, copy])
with inputs[0].open('rb') as f:
    if hashlib.file_digest(f, 'sha256').hexdigest() != y_value['stages'][0]['payload_sha256']:
        raise ValueError('Changed Y image input')
if len(inputs) != 5:
    raise ValueError('Expected four X payloads and one five-column Y payload')
paths.update([x_report, y_report, *inputs])
seen = set()
def visit(p):
    if p in seen:
        return
    seen.add(p)
    paths.add(p)
    for line in p.read_text().splitlines():
        if line.startswith('#include "'):
            visit(p.parent / line.split('"')[1])
visit(source)
def sha(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()
def write(p, value):
    tmp = p.with_suffix(p.suffix + '.tmp')
    tmp.write_text(json.dumps(value, indent=2) + '\n')
    tmp.replace(p)
bindings = {str(p.relative_to(root)): sha(p) for p in sorted(paths)}
stages = []
baseline = None
for mode in ('memcheck', 'synccheck', 'device', 'replay'):
    report = out / (mode + '.json')
    log = out / (mode + '.log')
    if report.exists() or log.exists():
        raise ValueError('Refusing to overwrite a previous stage')
    cmd = [str(binary), str(report), *map(str, inputs)]
    if mode in ('memcheck', 'synccheck'):
        cmd = ['/usr/local/cuda/bin/compute-sanitizer', '--tool', mode, '--error-exitcode', '99', *cmd]
    write(out / 'progress.json', {'state': 'waiting_for_gpu_lock', 'mode': mode, 'completed': stages})
    with (root / 'results/scalar_source_certificate_queue/queue.lock').open('w') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        write(out / 'progress.json', {'state': 'running', 'mode': mode, 'completed': stages})
        start = time.monotonic()
        with log.open('w') as stream:
            subprocess.run(cmd, check=True, cwd=root, stdout=stream, stderr=subprocess.STDOUT)
    value = json.loads(report.read_text())
    if not value['passed'] or value['X_source_rank'] != 4 or value['full_Bianchi_verified']:
        raise ValueError('Invalid wedge result or scope')
    if mode in ('memcheck', 'synccheck') and 'ERROR SUMMARY: 0 errors' not in log.read_text():
        raise ValueError('Missing sanitizer receipt')
    payload = Path(str(report) + '.bin')
    current = value, sha(payload)
    if baseline is None:
        baseline = current
    elif current != baseline:
        raise ValueError('Replay mismatch')
    stages.append({'mode': mode, 'wall_seconds': time.monotonic()-start,
                   'report_sha256': sha(report), 'log_sha256': sha(log),
                   'payload_sha256': current[1], 'result': value})
    write(out / 'progress.json', {'state': 'stage_passed', 'completed': stages})
    print(json.dumps(stages[-1]), flush=True)
if bindings != {str(p.relative_to(root)): sha(p) for p in sorted(paths)}:
    raise ValueError('Source, executable or input changed')
write(out / 'validation_report.json', {'passed': True, 'stages': stages,
    'source_and_binary_hashes': bindings, 'X_column_order': labels, 'Y_column_order': 'The five primitive kernel vectors in the first Cartan receipt',
    'prototype_only': True, 'full_Bianchi_verified': False,
    'boundary': 'Exact mixed exterior kernel in the constructed Clebsch convention only. A nonzero common relative X/Y rescaling leaves rank and nullity unchanged, but Cartesian coefficients require the missing normalization join. Momentum completion and full Bianchi verification are not claimed.'})
