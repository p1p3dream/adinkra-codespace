#!/usr/bin/env python3
"""Seal the gauge-quotient closure defect and preservation constraint replay."""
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
    out = root / 'results/null_offshell_closure_defect_v1'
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
    binary = out / 'null_offshell'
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
    records = lambda paths: [{'path': str(path.relative_to(root)), 'sha256': sha(path)} for path in paths]
    report = {
        'schema': 'null-offshell-closure-defect-run-v1', 'passed': True,
        'wall_seconds_two_runs': time.monotonic() - started,
        'binary_sha256': sha(binary), 'runner_path': str(Path(__file__).resolve().relative_to(root)),
        'runner_sha256': sha(Path(__file__)),
        'sources': records([root / p for p in ('cuda/null_offshell_closure_defect.cu',
                    'cuda/physical_null_susy_closure.cu', 'cuda/physical_null_graviton_arrow.cu')]),
        'artifacts': records(artifacts + dependencies + inputs),
        'boundary': 'The stated unextended component laws on the gauge quotient at one nonzero null momentum. Not an arbitrary-parent or arbitrary-auxiliary no-go.',
    }
    path = out / 'report.json'
    path.with_suffix('.tmp').write_text(json.dumps(report, indent=2) + '\n')
    path.with_suffix('.tmp').replace(path)
    print(json.dumps({'passed': True, 'wall_seconds_two_runs': report['wall_seconds_two_runs']}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('root', type=Path)
    run(parser.parse_args().root)
