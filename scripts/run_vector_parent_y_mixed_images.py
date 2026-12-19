#!/usr/bin/env python3
"""Validate non-Cartan exterior images of the five surviving Y combinations."""
import fcntl
import hashlib
import json
from pathlib import Path
import subprocess
import struct
import time

root = Path(__file__).resolve().parent.parent
out = root / 'results/vector_parent_y_mixed_images_v1'
out.mkdir(exist_ok=True)
binary = out / 'probe'
source = root / 'cuda/vector_parent_y_mixed_images.cu'
paths = {source, binary, Path(__file__).resolve(), root / 'cuda/common_parent_q2_dense_basis_cuda.cu'}
cartan_report = root / 'results/vector_parent_y_cartan_wedge_v1/validation_report.json'
cartan = json.loads(cartan_report.read_text())
assert cartan['passed']
labels = cartan['column_order']
inputs = []
for label, copy in labels:
    family = 'vector_parent_highest_embedding_v1' if copy == 1 else 'vector_parent_y_remaining_copies_v1'
    inputs.append(root / 'results' / family / f'{label}_copy{copy}_memcheck.json.bin')
if len(inputs) != 13:
    raise ValueError('Expected all thirteen source inputs')
for p in inputs:
    with p.open('rb') as f:
        if hashlib.file_digest(f, 'sha256').hexdigest() != cartan['source_and_binary_hashes'][str(p.relative_to(root))]:
            raise ValueError('Source input changed')
plan_report = root / 'results/spinor_y_noncartan_highest_v1/validation_report.json'
plan_value = json.loads(plan_report.read_text())
assert plan_value['passed'] and len(plan_value['stages']) == 4
plan = plan_report.parent / '10002_copy1_memcheck.json.plan.bin'
with plan.open('rb') as f:
    if hashlib.file_digest(f, 'sha256').hexdigest() != plan_value['stages'][0]['plan_sha256']:
        raise ValueError('Non-Cartan plan changed')
basis = cartan['stages'][0]['result']['kernel']
if len(basis) != 5 or any(len(v) != 13 for v in basis):
    raise ValueError('Expected five thirteen-coordinate kernel vectors')
kernel = out / 'input_kernel.i64le'
raw = struct.pack('<65q', *(c for v in basis for c in v))
if kernel.exists() and kernel.read_bytes() != raw:
    raise ValueError('Kernel serialization changed')
kernel.write_bytes(raw)
paths.update([cartan_report, plan_report, plan, kernel, *inputs])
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
    cmd = [str(binary), str(report), str(plan), str(kernel), *map(str, inputs)]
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
    if not value['passed'] or value['raising_bad'] != [0]*5 or value['full_Bianchi_verified']:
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
    'source_and_binary_hashes': bindings, 'source_column_order': labels, 'Y_kernel_basis': basis,
    'prototype_only': True, 'full_Bianchi_verified': False,
    'boundary': 'Non-Cartan exterior images of five Y combinations only. The four X images, joint mixed kernel, Cartesian normalization and full Bianchi identity remain separate gates.'})
