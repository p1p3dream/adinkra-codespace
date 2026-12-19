#!/usr/bin/env python3
"""Verify graded minimal-generator independence and the pure-spinor ideal."""
import fcntl
import hashlib
import json
from pathlib import Path
import subprocess
import time

root = Path(__file__).resolve().parent.parent
out = root / 'results/pure_spinor_minimal_generator_rank_v1'
out.mkdir(exist_ok=True)
binary = out / 'probe'
source = root / 'cuda/pure_spinor_minimal_generator_rank.cu'
paths = {source, binary, Path(__file__).resolve()}
inputs = [root / 'results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin']
labels = ['d1 degree2', 'd2 degree4', 'd3 degree5', 'd3 degree6 including linear multiples', 'd4 degree7', 'd5 degree9', 'd6 degree10', 'd6 degree11 including linear multiples', 'd7 degree12', 'd8 degree14', 'd9 degree16']
for family in ['component_susy_gauge_polynomial_v1', 'component_boson_closure_gauge_homotopy_v1', 'component_fermion_closure_euler_homotopy_v1', 'component_reducibility_closure_homotopy_v1']:
    folder = root / 'results' / family
    report = folder / 'validation_report.json'
    value = json.loads(report.read_text())
    if not value['passed']:
        raise ValueError('Unvalidated component input')
    payload = folder / 'device.json.bin'
    stage = next(s for s in value['stages'] if s['mode'] == 'device')
    with payload.open('rb') as f:
        if hashlib.file_digest(f, 'sha256').hexdigest() != stage['payload_sha256']:
            raise ValueError('Component payload changed')
    inputs.append(payload)
    paths.add(report)
paths.update(inputs)
global_report = root / 'results/pure_spinor_component_global_products_v1/validation_report.json'
if not json.loads(global_report.read_text())['passed']:
    raise ValueError('Global products not validated')
paths.add(global_report)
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
    value = json.loads(report.read_text())
    if not value['passed'] or not value['minimal_generator_independence_verified'] or not value['ideal_match_verified'] or value['ranks'] != [11,66,32,1255,352,352,231,7424,66,11,1] or value['resolution_exactness_verified'] or value['component_source_equivalence_verified']:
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
    'prototype_only': True, 'minimal_generator_independence_verified': True,
    'boundary': 'Full column ranks in every minimal-generator degree, including the lower-degree multiples in the two mixed cases. Exact integer FP64 Grams with modular inverse witnesses. A separate theorem must join this to the published minimal-resolution Betti table; physical source equivalence remains open.'})
