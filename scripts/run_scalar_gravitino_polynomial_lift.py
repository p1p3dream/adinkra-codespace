#!/usr/bin/env python3
"""Seal the polynomial gravitino descendant and gauge witness."""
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
    out = root / 'results/scalar_gravitino_polynomial_lift_v1'
    basis = root / 'results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin'
    dependency = root / 'results/h_spinor_1760_physical_join_v1/report.json'
    previous = json.loads(dependency.read_text())
    if not previous['passed']:
        raise ValueError('Basis dependency failed')
    for record in previous['sources'] + previous['artifacts'] + previous.get('historical_sources', []):
        if sha(root / record['path']) != record['sha256']:
            raise ValueError(f'Basis dependency drift: {record["path"]}')
    flux = root / 'results/physical_curvature_chain_map_v1/device_report.json.bin'
    flux_dependency = root / 'results/physical_curvature_chain_map_v1/report.json'
    flux_previous = json.loads(flux_dependency.read_text())
    if not flux_previous['passed']:
        raise ValueError('Curvature dependency failed')
    for record in flux_previous['sources'] + flux_previous['artifacts']:
        if sha(root / record['path']) != record['sha256']:
            raise ValueError(f'Curvature dependency drift: {record["path"]}')
    binary = out / 'gravitino_lift'
    values, artifacts = [], []
    started = time.monotonic()
    for mode in ('device_report', 'replay_report'):
        path = out / f'{mode}.json'
        with (out / f'{mode}.log').open('w') as log:
            subprocess.run([str(binary), str(basis), str(flux), str(path)], check=True, cwd=root,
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
        'schema': 'scalar-gravitino-polynomial-lift-run-v1', 'passed': True,
        'wall_seconds_two_runs': time.monotonic() - started,
        'sources': records([root / p for p in (
            'cuda/scalar_gravitino_polynomial_lift.cu', 'cuda/null_offshell_closure_defect.cu',
            'cuda/physical_null_susy_closure.cu', 'cuda/physical_null_graviton_arrow.cu',
            'src/eleven_dimensional_free_complex.rs')]),
        'artifacts': records(artifacts + [basis, dependency, flux, flux_dependency]),
        'binary_sha256': sha(binary),
        'runner_path': str(Path(__file__).resolve().relative_to(root)),
        'runner_sha256': sha(Path(__file__)),
        'racecheck_scope': 'Full executable, all launched kernels.',
        'arithmetic': 'Exact CUDA projector products, trace, right-inverse identities, and polynomial coefficient checks; host orchestration and serialization only.',
        'boundary': 'Polynomial gravitino first descendant modulo p^2, explicit gauge witness, and complete gamma-traceless parameter image. Not the full scalar source gauge resolution or an off-shell formulation.',
    }
    path = out / 'report.json'
    path.with_suffix('.tmp').write_text(json.dumps(report, indent=2) + '\n')
    path.with_suffix('.tmp').replace(path)
    print(json.dumps({'passed': True, 'wall_seconds_two_runs': report['wall_seconds_two_runs']}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('root', type=Path)
    run(parser.parse_args().root)
