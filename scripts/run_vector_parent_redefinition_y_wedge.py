#!/usr/bin/env python3
"""Validate the Y-projection rank of six redefinition sources."""
import fcntl
import hashlib
import json
from pathlib import Path
import subprocess
import time

root = Path(__file__).resolve().parent.parent
out = root / 'results/vector_parent_redefinition_y_wedge_v1'
out.mkdir(exist_ok=True)
binary = out / 'probe'
source = root / 'cuda/vector_parent_redefinition_y_wedge.cu'
paths = {source, binary, Path(__file__).resolve(), root / 'cuda/common_parent_q2_dense_basis_cuda.cu'}
inputs = []
labels = []
for family, expected in [('vector_parent_redefinition_highest_v1', 6)]:
    folder = root / 'results' / family
    report = folder / 'validation_report.json'
    value = json.loads(report.read_text())
    if not value['passed'] or len(value['stages']) != expected * 4:
        raise ValueError('Incomplete input validation')
    paths.add(report)
    for stage in value['stages']:
        if stage['mode'] != 'memcheck':
            continue
        label, copy = stage['source'], stage.get('copy', 1)
        stem = folder / f'{label}_copy{copy}_memcheck.json'
        payload = Path(str(stem) + '.bin')
        with payload.open('rb') as f:
            digest = hashlib.file_digest(f, 'sha256').hexdigest()
        if digest != stage['payload_sha256'] or not json.loads(stem.read_text())['passed']:
            raise ValueError('Invalid source payload')
        inputs.append(payload)
        labels.append([label, copy])
        paths.update([stem, payload])
if len(inputs) != 6 or len(set(map(tuple, labels))) != 6:
    raise ValueError('Expected six distinct source copies')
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
    if not value['passed'] or value['source_ranks'] != [6]*3 or value['full_Bianchi_verified']:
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
    'source_and_binary_hashes': bindings, 'column_order': labels,
    'prototype_only': True, 'full_Bianchi_verified': False,
    'boundary': 'Exact Cartan Y-projection of six redefinition sources only. A matching rank is joined to the previous first-kernel result using explicit exterior-square-zero inclusion. The X component and full normalized redefinition chain remain separate gates.'})
