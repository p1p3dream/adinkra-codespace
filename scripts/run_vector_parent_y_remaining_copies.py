#!/usr/bin/env python3
"""Validate the eight remaining Y highest-vector copies, without a Bianchi claim."""
import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time

root = Path(__file__).resolve().parent.parent
out = root / 'results/vector_parent_y_remaining_copies_v1'
out.mkdir(exist_ok=True)
manifest = root / 'results/vector_parent_first_bianchi_preflight_v1/source_fixture_recovery.json'
specs = [r for r in json.loads(manifest.read_text())['fixtures']
         if r['target_label'] == [1,0,0,0,2] and r['copy'] > 1]
jobs = [(r['source_label'],r['copy']) for r in specs]
if len(jobs) != 8 or len(set(jobs)) != 8:
    raise ValueError('Expected eight remaining Y copies')
fixtures = {(r['source_label'],r['copy']): (r['path'],r['coefficient_bytes']) for r in specs}
binary = root / 'results/vector_parent_highest_embedding_v1/probe_with_plan'
source = root / 'cuda/vector_parent_highest_embedding_with_plan.cu'
paths = {manifest, root / 'results/vector_parent_highest_embedding_v1/validation_report.json', binary, source, Path(__file__).resolve(), root / 'cuda/common_parent_q2_dense_basis_cuda.cu',
         root / 'results/vector_parent_inventory_v1/validation_report.json'}
seen = set()


def visit(p):
    if p in seen:
        return
    seen.add(p)
    paths.add(p)
    for line in p.read_text().splitlines():
        if line.startswith('#include "'):
            visit(p.parent / line.split('"')[1])


def sha(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def write(p, value):
    tmp = p.with_suffix(p.suffix + '.tmp')
    tmp.write_text(json.dumps(value, indent=2) + '\n')
    tmp.replace(p)


visit(source)
paths.update(root / fixtures[job][0] for job in jobs)
bindings = {str(p.relative_to(root)): sha(p) for p in sorted(paths)}
stages = []
for label, copy in jobs:
    baseline = None
    for mode in ('memcheck', 'synccheck', 'device', 'replay'):
        report = out / f'{label}_copy{copy}_{mode}.json'
        log = report.with_suffix('.log')
        if report.exists() or log.exists():
            raise ValueError('Refusing to overwrite previous stage')
        fixture, width = fixtures[label, copy]
        command = [str(binary), label, '10002', str(root / fixture), str(width), str(report)]
        if mode in ('memcheck', 'synccheck'):
            command = ['/usr/local/cuda/bin/compute-sanitizer', '--tool', mode,
                       '--error-exitcode', '99', *command]
        write(out / 'progress.json', {'state': 'waiting_for_gpu_lock', 'source': label,
                                     'mode': mode, 'completed': stages})
        with (root / 'results/scalar_source_certificate_queue/queue.lock').open('w') as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            write(out / 'progress.json', {'state': 'running', 'source': label,
                                         'mode': mode, 'completed': stages})
            start = time.monotonic()
            with log.open('w') as stream:
                subprocess.run(command, check=True, cwd=root,
                               stdout=stream, stderr=subprocess.STDOUT)
        value = json.loads(report.read_text())
        if not value['passed'] or value['raising_bad'] != [0]*5 or value['source'] != label:
            raise ValueError('Highest-weight validation failed')
        if not value['highest_weight_embedding_only'] or value['Bianchi_identity_verified']:
            raise ValueError('Incorrect mathematical scope')
        if mode in ('memcheck', 'synccheck') and 'ERROR SUMMARY: 0 errors' not in log.read_text():
            raise ValueError('Missing sanitizer receipt')
        payload, plan = Path(str(report) + '.bin'), Path(str(report) + '.plan.bin')
        current = value, sha(payload), sha(plan)
        if baseline is None:
            baseline = current
        elif current != baseline:
            raise ValueError('Replay mismatch')
        else:
            for p in (payload, plan):
                canonical = p.with_name(p.name.replace('_' + mode + '.', '_memcheck.', 1))
                temporary = p.with_suffix(p.suffix + '.verified_link')
                os.link(canonical, temporary)
                temporary.replace(p)
        stages.append({'source': label, 'copy': copy, 'mode': mode,
                       'wall_seconds': time.monotonic()-start,
                       'report_sha256': sha(report), 'log_sha256': sha(log),
                       'payload_sha256': current[1], 'plan_sha256': current[2]})
        write(out / 'progress.json', {'state': 'stage_passed', 'completed': stages})
        print(json.dumps(stages[-1]), flush=True)
if bindings != {str(p.relative_to(root)): sha(p) for p in sorted(paths)}:
    raise ValueError('Source, executable or input changed')
write(out / 'validation_report.json', {
    'passed': True, 'sources': jobs, 'stages': stages,
    'source_and_binary_hashes': bindings, 'prototype_only': True,
    'Bianchi_identity_verified': False,
    'boundary': 'Eight remaining highest-vector copies only. Full 13-copy independence, exterior derivative residuals and Cartesian torsion normalization remain separate gates.',
})
