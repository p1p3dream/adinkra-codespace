#!/usr/bin/env python3
"""Seal the finite Lorentz character inventory."""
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
    out = root / 'results/scalar_theta28_dressed_inventory_v1'
    dependency = root / 'results/scalar_theta28_character_inventory_v1/report.json'
    prior = json.loads(dependency.read_text())
    if not prior['passed']:
        raise ValueError('Character dependency failed')
    for record in prior['sources'] + prior['artifacts']:
        if sha(root / record['path']) != record['sha256']:
            raise ValueError('Character dependency drift')
    input_path = root / 'results/scalar_theta28_character_inventory_v1/device_report.json.bin'
    binary = out / 'dressed_inventory'
    values, artifacts = [], []
    started = time.monotonic()
    for mode in ('device_report', 'replay_report'):
        path = out / f'{mode}.json'
        with (out / f'{mode}.log').open('w') as log:
            subprocess.run([str(binary), str(input_path), str(path)], check=True, cwd=root,
                           stdout=log, stderr=subprocess.STDOUT)
        values.append(json.loads(path.read_text()))
        artifacts.extend([path, Path(str(path) + '.bin')])
    if not values[0]['passed'] or values[0] != values[1] or sha(artifacts[1]) != sha(artifacts[3]):
        raise ValueError('Exact replay mismatch')
    for name, marker in [('memcheck', 'ERROR SUMMARY: 0 errors'),
                         ('solver_racecheck', 'RACECHECK SUMMARY: 0 hazards displayed (0 errors, 0 warnings)')]:
        path = out / f'{name}_report.json'
        log = out / f'{name}.log'
        payload = Path(str(path) + '.bin')
        if json.loads(path.read_text()) != values[0] or marker not in log.read_text():
            raise ValueError(f'{name} gate')
        if sha(payload) != sha(artifacts[1]):
            raise ValueError(f'{name} payload mismatch')
        artifacts.extend([path, log, payload])
    records = lambda paths: [{'path': str(path.relative_to(root)), 'sha256': sha(path)} for path in paths]
    report = {
        'schema': 'scalar-theta28-dressed-inventory-run-v1', 'passed': True,
        'wall_seconds_two_runs': time.monotonic() - started,
        'sources': records([root / p for p in (
            'cuda/scalar_theta28_dressed_inventory.cu', 'cuda/scalar_theta28_character_inventory.cu',
            'scripts/run_scalar_theta28_dressed_inventory.sh')]),
        'artifacts': records(artifacts + [input_path, dependency]),
        'binary_sha256': sha(binary),
        'runner_path': str(Path(__file__).resolve().relative_to(root)),
        'runner_sha256': sha(Path(__file__)),
        'racecheck_scope': 'Full replay of all custom kernels; no vendor algebra kernels.',
        'arithmetic': 'Exact GPU weight multiplicities, signed Weyl sums, and gcd-cancelled dimensions; host orchestration and serialization only.',
        'boundary': 'Exact source character and bounded ambient-operator multiplicities. Not a full scalar gauge resolution or off-shell formulation.',
    }
    path = out / 'report.json'
    path.with_suffix('.tmp').write_text(json.dumps(report, indent=2) + '\n')
    path.with_suffix('.tmp').replace(path)
    print(json.dumps({'passed': True, 'wall_seconds_two_runs': report['wall_seconds_two_runs']}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('root', type=Path)
    run(parser.parse_args().root)
