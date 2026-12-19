#!/usr/bin/env python3
"""Seal the constrained-source comparison validation."""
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
    out = root / 'results/scalar_null_subquotient_v1'
    dependencies = []
    for name in ('h_spinor_1760_physical_join_v1', 'physical_null_graviton_arrow_v1', 'physical_null_susy_closure_v1'):
        path = root / 'results' / name / 'report.json'
        data = json.loads(path.read_text())
        if not data['passed']:
            raise ValueError('Dependency failed')
        for record in data['artifacts'] + data['sources'] + data.get('historical_sources', []):
            if sha(root / record['path']) != record['sha256']:
                raise ValueError(f'Dependency drift: {record["path"]}')
        dependencies.append(path)
    inputs = [root / p for p in (
        'results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin',
        'results/physical_null_graviton_arrow_v1/device_report.json.bin',
        'results/physical_null_susy_closure_v1/device_report.json.bin',
    )]
    artifacts, values = [], []
    binary = out / 'scalar_null'
    started = time.monotonic()
    for mode in ('device_report', 'replay_report'):
        path = out / f'{mode}.json'
        with (out / f'{mode}.log').open('w') as log:
            subprocess.run([str(binary), *map(str, inputs), str(path)], check=True, cwd=root,
                           stdout=log, stderr=subprocess.STDOUT)
        values.append(json.loads(path.read_text()))
        artifacts.extend([path, Path(str(path) + '.bin')])
    if not values[0]['passed'] or values[0] != values[1] or sha(artifacts[1]) != sha(artifacts[3]):
        raise ValueError('Exact replay mismatch')
    for name, marker in [('memcheck', 'ERROR SUMMARY: 0 errors'),
                         ('solver_racecheck', 'RACECHECK SUMMARY: 0 hazards displayed (0 errors, 0 warnings)')]:
        path = out / f'{name}_report.json'
        log = out / f'{name}.log'
        if json.loads(path.read_text()) != values[0] or marker not in log.read_text():
            raise ValueError(f'{name} gate')
        artifacts.extend([path, log])
    records = lambda paths: [{'path': str(path.relative_to(root)), 'sha256': sha(path)} for path in paths]
    report = {
        'schema': 'scalar-null-subquotient-run-v1', 'passed': True,
        'wall_seconds_two_runs': time.monotonic() - started,
        'binary_sha256': sha(binary), 'runner_path': str(Path(__file__).resolve().relative_to(root)),
        'runner_sha256': sha(Path(__file__)),
        'sources': records([root / p for p in ('cuda/scalar_null_subquotient.cu', 'cuda/null_offshell_closure_defect.cu',
                    'cuda/physical_null_susy_closure.cu', 'cuda/physical_null_graviton_arrow.cu')]),
        'artifacts': records(artifacts + dependencies + inputs),
        'racecheck_scope': 'All defect::rank calls; other kernels not race-instrumented.',
        'boundary': 'Fixed-null constrained scalar-source comparison and explicit finite-fibre gauge quotient. No spacetime-local prepotential claim.',
    }
    path = out / 'report.json'
    path.with_suffix('.tmp').write_text(json.dumps(report, indent=2) + '\n')
    path.with_suffix('.tmp').replace(path)
    print(json.dumps({'passed': True, 'wall_seconds_two_runs': report['wall_seconds_two_runs']}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('root', type=Path)
    run(parser.parse_args().root)
