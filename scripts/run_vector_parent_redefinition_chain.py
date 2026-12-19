#!/usr/bin/env python3
"""Validate the full normalized abstract redefinition chain on six sources."""
import fcntl
import hashlib
import json
from pathlib import Path
import subprocess
import struct
import time

root = Path(__file__).resolve().parent.parent
out = root / 'results/vector_parent_redefinition_chain_v1'
out.mkdir(exist_ok=True)
binary = out / 'probe'
source = root / 'cuda/vector_parent_redefinition_chain.cu'
paths = {source, binary, Path(__file__).resolve(), root / 'cuda/common_parent_q2_dense_basis_cuda.cu'}
source_report = root / 'results/vector_parent_redefinition_highest_v1/validation_report.json'
source_value = json.loads(source_report.read_text())
assert source_value['passed'] and len(source_value['stages']) == 24
inputs, labels = [], []
for stage in source_value['stages']:
    if stage['mode'] != 'memcheck':
        continue
    label, copy = stage['source'], stage['copy']
    payload = source_report.parent / f'{label}_copy{copy}_memcheck.json.bin'
    with payload.open('rb') as f:
        if hashlib.file_digest(f, 'sha256').hexdigest() != stage['payload_sha256']:
            raise ValueError('Redefinition source changed')
    inputs.append(payload)
    labels.append([label, copy])
plan_report = root / 'results/spinor_y_noncartan_highest_v1/validation_report.json'
plan_value = json.loads(plan_report.read_text())
assert plan_value['passed'] and len(plan_value['stages']) == 4
plan = plan_report.parent / '10002_copy1_memcheck.json.plan.bin'
with plan.open('rb') as f:
    if hashlib.file_digest(f, 'sha256').hexdigest() != plan_value['stages'][0]['plan_sha256']:
        raise ValueError('X projection plan changed')
paths.update([source_report, plan_report, plan, *inputs])
x_report = root / 'results/vector_parent_redefinition_x_images_v1/validation_report.json'
x_value = json.loads(x_report.read_text())
if not x_value['passed'] or len(x_value['stages']) != 4 or x_value['source_column_order'] != labels:
    raise ValueError('X image validation or column order')
x_input = x_report.parent / 'memcheck.json.bin'
with x_input.open('rb') as f:
    if hashlib.file_digest(f, 'sha256').hexdigest() != x_value['stages'][0]['payload_sha256']:
        raise ValueError('X image changed')
paths.update([x_report, x_input])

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
    cmd = [str(binary), str(report), str(plan), str(x_input), *map(str, inputs)]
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
    if not value['passed'] or value['raising_bad'] != [0]*5 or value['full_Bianchi_verified'] or not value['abstract_redefinition_chain_verified'] or value['chain_checks'] != 6*value['ambient_rows']:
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
    'source_and_binary_hashes': bindings, 'source_column_order': labels,
    'prototype_only': True, 'full_Bianchi_verified': False,
    'boundary': 'Normalized abstract zero-momentum redefinition chain on the six selected source maps only. The physical Cartesian coefficient conversion, momentum-dependent completion and unrestricted deformation cohomology are not certified.'})
