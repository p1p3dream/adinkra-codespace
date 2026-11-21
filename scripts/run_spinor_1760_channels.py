#!/usr/bin/env python3
"""Replay and seal the explicit 1760-to-bosonic-channel certificates."""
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
    out = root / 'results/spinor_1760_bosonic_channels_v1'
    basis = root / 'results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin'
    deps = [root / 'results' / name / 'report.json' for name in
            ('h_spinor_1760_projector_v1', 'h_spinor_1760_physical_join_v1')]
    for path in deps:
        report = json.loads(path.read_text())
        if not report['passed']:
            raise ValueError('Dependency failed')
        for record in report.get('artifacts', []) + report.get('sources', []):
            if sha(root / record['path']) != record['sha256']:
                raise ValueError('Dependency drift')
    binary = out / 'bosonic_channels'
    values, artifacts = [], []
    start = time.monotonic()
    for mode in ('device_report', 'replay_report'):
        path = out / f'{mode}.json'
        with (out / f'{mode}.log').open('w') as log:
            subprocess.run([str(binary), str(basis), str(path)], check=True,
                           cwd=root, stdout=log, stderr=subprocess.STDOUT)
        values.append(json.loads(path.read_text()))
        artifacts.extend([path, Path(str(path) + '.bin')])
    if not values[0]['passed'] or values[0] != values[1] or sha(artifacts[1]) != sha(artifacts[3]):
        raise ValueError('Replay mismatch')
    records = lambda paths: [{'path': str(path.relative_to(root)), 'sha256': sha(path)} for path in paths]
    report = {
        'schema': 'spinor-1760-bosonic-channels-run-v1', 'passed': True,
        'wall_seconds_two_runs': time.monotonic() - start,
        'sources': records([root / p for p in ('cuda/spinor_1760_bosonic_channels.cu', 'cuda/physical_null_graviton_arrow.cu')]),
        'artifacts': records(artifacts + deps + [basis]),
        'binary_sha256': sha(binary), 'runner_path': str(Path(__file__).resolve().relative_to(root)),
        'runner_sha256': sha(Path(__file__)),
        'boundary': 'Lorentz tensor maps and minuscule inventory. No auxiliary dynamics or SUSY closure inferred.',
    }
    path = out / 'report.json'
    path.with_suffix('.tmp').write_text(json.dumps(report, indent=2) + '\n')
    path.with_suffix('.tmp').replace(path)
    print(json.dumps({'passed': True, 'wall_seconds_two_runs': report['wall_seconds_two_runs']}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('root', type=Path)
    run(parser.parse_args().root)
