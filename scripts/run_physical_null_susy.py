#!/usr/bin/env python3
"""Replay and seal the physical null supercharge maps without CPU algebra."""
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
    out = root / 'results/physical_null_susy_closure_v1'
    sources = ['cuda/physical_null_susy_closure.cu', 'cuda/physical_null_graviton_arrow.cu']
    dependencies = []
    for name in ('h_spinor_1760_physical_join_v1', 'physical_null_graviton_arrow_v1'):
        path = root / 'results' / name / 'report.json'
        report = json.loads(path.read_text())
        if not report['passed']:
            raise ValueError('Failed dependency')
        for artifact in report['artifacts'] + report['sources'] + report.get('historical_sources', []):
            if sha(root / artifact['path']) != artifact['sha256']:
                raise ValueError(f'Dependency drift: {artifact["path"]}')
        dependencies.append(path)
    basis = root / 'results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin'
    reps = root / 'results/physical_null_graviton_arrow_v1/device_report.json.bin'
    dependencies.extend([basis, reps])
    binary = out / 'physical_null_susy'
    started = time.monotonic()
    values, artifacts = [], []
    for mode in ('device_report', 'replay_report'):
        path = out / f'{mode}.json'
        with (out / f'{mode}.log').open('w') as log:
            subprocess.run([str(binary), str(basis), str(reps), str(path)], check=True,
                           cwd=root, stdout=log, stderr=subprocess.STDOUT)
        values.append(json.loads(path.read_text()))
        artifacts.extend([path, Path(str(path) + '.bin')])
    if not values[0]['passed'] or values[0] != values[1] or sha(artifacts[1]) != sha(artifacts[3]):
        raise ValueError('Exact replay mismatch')
    records = lambda paths: [{'path': str(path.relative_to(root)), 'sha256': sha(path)} for path in paths]
    report = {
        'schema': 'physical-null-susy-closure-run-v1', 'passed': True,
        'wall_seconds_two_runs': time.monotonic() - started,
        'sources': records([root / path for path in sources]),
        'historical_sources': records(sorted((out / 'source_snapshot').iterdir())),
        'artifacts': records(artifacts + dependencies),
        'binary_sha256': sha(binary), 'runner_path': str(Path(__file__).resolve().relative_to(root)),
        'runner_sha256': sha(Path(__file__)),
        'reference': 'https://arxiv.org/abs/0903.0259',
        'boundary': 'Known on-shell component formulas replayed in the pinned physical representative basis. No off-shell closure or scalar-superfield decomposition.',
    }
    path = out / 'report.json'
    path.with_suffix('.tmp').write_text(json.dumps(report, indent=2) + '\n')
    path.with_suffix('.tmp').replace(path)
    print(json.dumps({'passed': True, 'wall_seconds_two_runs': report['wall_seconds_two_runs']}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('root', type=Path)
    run(parser.parse_args().root)
