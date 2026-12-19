#!/usr/bin/env python3
"""Seal the generic fixed-target common-parent obstruction."""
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
    out = root / 'results/timelike_common_parent_obstruction_v1'
    basis = root / 'results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin'
    dependency = root / 'results/h_spinor_1760_physical_join_v1/report.json'
    previous = json.loads(dependency.read_text())
    if not previous['passed']:
        raise ValueError('Basis dependency failed')
    for record in previous.get('sources', []) + previous.get('artifacts', []):
        if sha(root / record['path']) != record['sha256']:
            raise ValueError('Basis dependency drift')
    binary = out / 'parent_obstruction'
    values, artifacts = [], []
    started = time.monotonic()
    for mode in ('device_report', 'replay_report'):
        path = out / f'{mode}.json'
        with (out / f'{mode}.log').open('w') as log:
            subprocess.run([str(binary), str(basis), str(path)], check=True,
                           stdout=log, stderr=subprocess.STDOUT)
        values.append(json.loads(path.read_text()))
        artifacts.extend([path, Path(str(path) + '.bin')])
    if not values[0]['passed'] or values[0] != values[1] or sha(artifacts[1]) != sha(artifacts[3]):
        raise ValueError('Replay mismatch')
    for name, marker in [('memcheck', 'ERROR SUMMARY: 0 errors'),
                         ('solver_racecheck', 'RACECHECK SUMMARY: 0 hazards displayed (0 errors, 0 warnings)')]:
        path = out / f'{name}_report.json'
        log = out / f'{name}.log'
        if json.loads(path.read_text()) != values[0] or marker not in log.read_text():
            raise ValueError(f'{name} gate')
        artifacts.extend([path, log])
    records = lambda paths: [{'path': str(path.relative_to(root)), 'sha256': sha(path)} for path in paths]
    report = {
        'schema': 'timelike-common-parent-obstruction-run-v1', 'passed': True,
        'wall_seconds_two_runs': time.monotonic() - started,
        'sources': records([root / p for p in ('cuda/timelike_common_parent_obstruction.cu', 'cuda/euler_factor_26.cu',
                    'cuda/null_offshell_closure_defect.cu', 'cuda/physical_null_susy_closure.cu',
                    'cuda/physical_null_graviton_arrow.cu')]),
        'artifacts': records(artifacts + [basis, dependency]),
        'binary_sha256': sha(binary), 'runner_path': str(Path(__file__).resolve().relative_to(root)),
        'runner_sha256': sha(Path(__file__)),
        'racecheck_scope': 'Only defect::rank, all rank calls. Not all kernels.',
        'arithmetic': 'Exact CUDA integer products, Gram matrices and three-prime ranks. No CPU coefficient arithmetic.',
        'boundary': 'Any polynomial-local off-shell parent strictly intertwining all SUSY generators into the fixed unextended target modulo gauge has zero target quotient image. Auxiliary targets and on-shell-constrained sources remain outside this claim.',
    }
    path = out / 'report.json'
    path.with_suffix('.tmp').write_text(json.dumps(report, indent=2) + '\n')
    path.with_suffix('.tmp').replace(path)
    print(json.dumps({'passed': True, 'wall_seconds_two_runs': report['wall_seconds_two_runs']}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('root', type=Path)
    run(parser.parse_args().root)
