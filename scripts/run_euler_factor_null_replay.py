#!/usr/bin/env python3
"""Seal the null replay of the timelike Euler-factor witness."""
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
    out = root / 'results/euler_factor_null_replay_v1'
    basis = root / 'results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin'
    dependency = root / 'results/euler_factor_26_v1/report.json'
    previous = json.loads(dependency.read_text())
    if not previous['passed']:
        raise ValueError('Basis dependency failed')
    for record in previous.get('sources', []) + previous.get('artifacts', []):
        if sha(root / record['path']) != record['sha256']:
            raise ValueError('Basis dependency drift')
    binary = out / 'null_factor'
    witness = root / 'results/euler_factor_26_v1/device_report.json.bin'
    values, artifacts = [], []
    started = time.monotonic()
    for mode in ('device_report', 'replay_report'):
        path = out / f'{mode}.json'
        with (out / f'{mode}.log').open('w') as log:
            subprocess.run([str(binary), str(basis), str(witness), str(path)], check=True,
                           stdout=log, stderr=subprocess.STDOUT)
        values.append(json.loads(path.read_text()))
        artifacts.append(path)
    if not values[0]['passed'] or values[0] != values[1]:
        raise ValueError('Replay mismatch')
    for name, marker in [('memcheck', 'ERROR SUMMARY: 0 errors')]:
        path = out / f'{name}_report.json'
        log = out / f'{name}.log'
        if json.loads(path.read_text()) != values[0] or marker not in log.read_text():
            raise ValueError(f'{name} gate')
        artifacts.extend([path, log])
    records = lambda paths: [{'path': str(path.relative_to(root)), 'sha256': sha(path)} for path in paths]
    report = {
        'schema': 'euler-factor-null-replay-run-v1', 'passed': True,
        'wall_seconds_two_runs': time.monotonic() - started,
        'sources': records([root / p for p in ('cuda/euler_factor_null_replay.cu', 'cuda/euler_factor_26.cu',
                    'cuda/null_offshell_closure_defect.cu', 'cuda/physical_null_susy_closure.cu',
                    'cuda/physical_null_graviton_arrow.cu')]),
        'artifacts': records(artifacts + [basis, dependency, witness]),
        'binary_sha256': sha(binary), 'runner_path': str(Path(__file__).resolve().relative_to(root)),
        'runner_sha256': sha(Path(__file__)),
        'arithmetic': 'Exact bounded integer FP16 inputs with FP32 Tensor Core accumulation; int64 residuals; imported coefficients without refitting.',
        'boundary': 'An explicit shared Euler factor, not an auxiliary supermultiplet, off-shell completion, or universal parent exclusion.',
    }
    path = out / 'report.json'
    path.with_suffix('.tmp').write_text(json.dumps(report, indent=2) + '\n')
    path.with_suffix('.tmp').replace(path)
    print(json.dumps({'passed': True, 'wall_seconds_two_runs': report['wall_seconds_two_runs']}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('root', type=Path)
    run(parser.parse_args().root)
