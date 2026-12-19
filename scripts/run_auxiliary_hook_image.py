#!/usr/bin/env python3
"""Seal an exact annihilator certificate for the hook-only auxiliary repair."""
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
    out = root / 'results/auxiliary_hook_image_probe_v1'
    basis = root / 'results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin'
    dependencies = [root / 'results' / name / 'report.json' for name in
                    ('h_spinor_1760_physical_join_v1', 'null_offshell_closure_defect_v1', 'spinor_1760_bosonic_channels_v1')]
    for path in dependencies:
        report = json.loads(path.read_text())
        if not report['passed']:
            raise ValueError('Dependency failed')
        for record in report.get('sources', []) + report.get('artifacts', []):
            if sha(root / record['path']) != record['sha256']:
                raise ValueError('Dependency drift')
    binary = out / 'auxiliary_hook_probe'
    values, artifacts = [], []
    started = time.monotonic()
    for mode in ('device_report', 'replay_report'):
        path = out / f'{mode}.json'
        with (out / f'{mode}.log').open('w') as log:
            subprocess.run([str(binary), str(basis), str(path)], check=True, cwd=root,
                           stdout=log, stderr=subprocess.STDOUT)
        values.append(json.loads(path.read_text()))
        artifacts.extend([path, Path(str(path) + '.bin')])
    if not values[0]['passed'] or values[0] != values[1] or sha(artifacts[1]) != sha(artifacts[3]):
        raise ValueError('Replay mismatch')
    records = lambda paths: [{'path': str(path.relative_to(root)), 'sha256': sha(path)} for path in paths]
    report = {
        'schema': 'auxiliary-hook-image-run-v1', 'passed': True,
        'wall_seconds_two_runs': time.monotonic() - started,
        'sources': records([root / p for p in ('cuda/auxiliary_hook_image_probe.cu',
                   'cuda/null_offshell_closure_defect.cu', 'cuda/physical_null_susy_closure.cu', 'cuda/physical_null_graviton_arrow.cu')]),
        'artifacts': records(artifacts + dependencies + [basis]),
        'binary_sha256': sha(binary), 'runner_path': str(Path(__file__).resolve().relative_to(root)),
        'runner_sha256': sha(Path(__file__)),
        'boundary': 'Exact zero/nonzero annihilator witness in the fixed zero-derivative auxiliary-injection class. The pure-form image checks do not solve shared coupling equations.',
    }
    path = out / 'report.json'
    path.with_suffix('.tmp').write_text(json.dumps(report, indent=2) + '\n')
    path.with_suffix('.tmp').replace(path)
    print(json.dumps({'passed': True, 'wall_seconds_two_runs': report['wall_seconds_two_runs']}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('root', type=Path)
    run(parser.parse_args().root)
