#!/usr/bin/env python3
"""Validate five vector-parent Y coupling templates, without a Bianchi claim."""
import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time

root = Path(__file__).resolve().parent.parent
out = root / 'results/vector_parent_highest_embedding_v1'
parser = argparse.ArgumentParser()
parser.add_argument('--sources', nargs='+', default=['00002', '10010', '10002', '20002', '01002'])
args = parser.parse_args()
fixtures = {
    '00002': ('data/eleven_dimensional_spinor_bridge/level16_00002_highest_weight_kernel.i16le', 2),
    '10010': ('data/eleven_dimensional_spinor_bridge/level16_10010_highest_weight_kernel.i16le', 2),
    '10002': ('data/eleven_dimensional_spinor_bridge/level16_10002_highest_weight_kernel_1.i16le', 2),
    '20002': ('results/q2_stage/pa_globality_level16_legacy_exact/20002.kernel.bin.copy1.i64le', 8),
    '01002': ('results/q2_stage/pa_globality_level16_legacy_exact/01002.kernel.bin.copy1.i64le', 8),
}
if len(set(args.sources)) != len(args.sources) or any(s not in fixtures for s in args.sources):
    raise ValueError('Unsupported or duplicated source')
binary = out / 'probe_with_plan'
source = root / 'cuda/vector_parent_highest_embedding_with_plan.cu'
paths = {binary, source, Path(__file__).resolve(), root / 'cuda/common_parent_q2_dense_basis_cuda.cu',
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
paths.update(root / fixtures[s][0] for s in args.sources)
bindings = {str(p.relative_to(root)): sha(p) for p in sorted(paths)}
stages = []
for label in args.sources:
    baseline = None
    for mode in ('memcheck', 'synccheck', 'device', 'replay'):
        report = out / f'{label}_copy1_{mode}.json'
        log = report.with_suffix('.log')
        if report.exists() or log.exists():
            raise ValueError('Refusing to overwrite previous stage')
        fixture, width = fixtures[label]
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
        stages.append({'source': label, 'copy': 1, 'mode': mode,
                       'wall_seconds': time.monotonic()-start,
                       'report_sha256': sha(report), 'log_sha256': sha(log),
                       'payload_sha256': current[1], 'plan_sha256': current[2]})
        write(out / 'progress.json', {'state': 'stage_passed', 'completed': stages})
        print(json.dumps(stages[-1]), flush=True)
if bindings != {str(p.relative_to(root)): sha(p) for p in sorted(paths)}:
    raise ValueError('Source, executable or input changed')
write(out / 'validation_report.json', {
    'passed': True, 'sources': args.sources, 'stages': stages,
    'source_and_binary_hashes': bindings, 'prototype_only': True,
    'Bianchi_identity_verified': False,
    'boundary': 'Five highest-weight embedding templates only. Full 13-copy independence, exterior derivative residuals and Cartesian torsion normalization remain separate gates.',
})
