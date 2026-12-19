#!/usr/bin/env python3
"""Bind and replay the fixed-weight null-curvature bound on the device."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import time


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def run(root):
    root = root.resolve()
    out = root / 'results/ph_null_bound_v1'
    out.mkdir(parents=True, exist_ok=True)
    manifest_path = root / 'results/q2_ph24_degree_correct_v1/manifest.json'
    manifest = json.loads(manifest_path.read_text())
    frame = root / 'results/q2_ph24_degree_correct_v1/system297_sym2_frobenius_v2.bin'
    expected = next(x['sha256'] for x in manifest['artifacts'] if x['path'] == str(frame.relative_to(root)))
    if sha(frame) != expected:
        raise ValueError('Frame content differs from the accepted factor manifest')
    binary = out / 'null_bound'
    started = time.monotonic()
    reports = []
    for suffix in ('device_report', 'replay_report'):
        report = out / f'{suffix}.json'
        with (out / f'{suffix}.log').open('w') as log:
            subprocess.run([str(binary), str(frame), str(report)], cwd=root,
                           stdout=log, stderr=subprocess.STDOUT, check=True)
        value = json.loads(report.read_text())
        if not value['passed'] or value['curvature_ranks'] != [55] * 3:
            raise ValueError('Curvature bound failed')
        reports.append(value)
    for key in reports[0]:
        if key not in ('target_f_kernel_ms', 'selected_block') and reports[0][key] != reports[1][key]:
            raise ValueError(f'Replay changed {key}')
    sources = [
        'cuda/ph_null_momentum_bound.cu', 'cuda/q2_ph24_physical_join.cu',
        'cuda/q2_ph24_sym2_highest.cu', 'cuda/common_parent_q2_dense_basis_cuda.cu',
        'cuda/common_parent_q2_recoupler_sparse_solver_cuda.cu',
        'cuda/common_parent_q2_recoupler_sparse_solver.cuh',
        'scripts/run_ph_null_momentum_bound.py',
    ]
    result = {
        'schema': 'ph-null-bound-run-v1', 'passed': True,
        'wall_seconds_two_runs': time.monotonic() - started,
        'input_frame': {'path': str(frame.relative_to(root)), 'sha256': expected},
        'factor_manifest_sha256': sha(manifest_path), 'binary_sha256': sha(binary),
        'sources': [{'path': p, 'sha256': sha(root / p)} for p in sources],
        'artifacts': [{'path': str((out / f'{s}.json').relative_to(root)),
                       'sha256': sha(out / f'{s}.json')} for s in ('device_report', 'replay_report')],
        'null_zero_momentum_orders': [5, 6, 7, 8],
        'does_not_assert': ['global curvature vanishing', 'whole-complex exactness',
                            'unrestricted parent nonexistence', 'irreducibility'],
    }
    temporary = out / 'report.json.tmp'
    temporary.write_text(json.dumps(result, indent=2) + '\n')
    temporary.replace(out / 'report.json')
    print(json.dumps({'passed': True, 'null_zero_orders': [5, 6, 7, 8],
                      'wall_seconds_two_runs': result['wall_seconds_two_runs']}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('root', type=Path)
    run(parser.parse_args().root)
