#!/usr/bin/env python3
"""Seal the two-derivative theta-25 fermionic identity on the full constrained source."""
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
    out = root / 'results/scalar_theta25_two_derivative_fermion_v1'
    basis = root / 'results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin'
    dependency = root / 'results/h_spinor_1760_physical_join_v1/report.json'
    previous = json.loads(dependency.read_text())
    if not previous['passed']:
        raise ValueError('Basis dependency failed')
    for record in previous['sources'] + previous['artifacts'] + previous.get('historical_sources', []):
        if sha(root / record['path']) != record['sha256']:
            raise ValueError(f'Basis dependency drift: {record["path"]}')
    additional = [root / 'results/scalar_theta26_dressed_obstruction_v1/report.json', root / 'results/scalar_theta26_character_inventory_v1/report.json']
    for path in additional:
        prior = json.loads(path.read_text())
        if not prior['passed']:
            raise ValueError('Dependency failed')
        for record in prior['sources'] + prior['artifacts'] + prior.get('historical_sources', []):
            if sha(root / record['path']) != record['sha256']:
                raise ValueError(f'Dependency drift: {record["path"]}')
    export_path = root / 'results/scalar_theta25_e_cache_v1/report.json'
    export = json.loads(export_path.read_text())
    if not export['passed']:
        raise ValueError('Input export failed')
    export_artifacts = []
    for record in export['records']:
        path = root / record['path']
        if sha(path) != record['sha256']:
            raise ValueError('Export dependency drift')
        export_artifacts.append(path)
    inputs = [basis, root / 'results/scalar_theta25_operator_export_v1/device_report.json.operators.bin', root / 'results/scalar_theta25_e_cache_v1/device_report.bin']
    binary = out / 'two_derivative_fermion'
    values, artifacts = [], []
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
                         ('synccheck', 'ERROR SUMMARY: 0 errors')]:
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
        'schema': 'scalar-theta25-two-derivative-fermion-run-v1', 'passed': True,
        'wall_seconds_two_runs': time.monotonic() - started,
        'sources': records([root / p for p in (
            'cuda/scalar_theta25_two_derivative_fermion.cu', 'cuda/scalar_theta29_operator_library.cuh',
            'cuda/scalar_theta28_ambient_operator_library.cuh', 'cuda/scalar_theta25_source_operator_library.cuh',
            'cuda/null_offshell_closure_defect.cu',
            'cuda/physical_null_susy_closure.cu', 'cuda/physical_null_graviton_arrow.cu',
            'scripts/run_scalar_theta25_two_derivative_fermion.sh')]),
        'artifacts': records(artifacts + inputs + [dependency, export_path] + additional + export_artifacts),
        'binary_sha256': sha(binary),
        'runner_path': str(Path(__file__).resolve().relative_to(root)),
        'runner_sha256': sha(Path(__file__)),
        'concurrency_validation': 'Every launched kernel is checked to use zero static shared memory; no dynamic shared allocation. Full-source memcheck, full-source synccheck, unique output-slot ownership and atomic shared counters, plus two exact replays. Racecheck detects only shared-memory hazards and is not an applicable global-memory proof.',
        'arithmetic': 'Exact GPU identity on every constrained source septuple, int64 precombined operators, int128 final sums, cached source E, independent uncompressed L controls, and a target-coefficient mutation control; host orchestration and serialization only.',
        'boundary': 'Constructive degree-five polynomial ambient extension of two derivatives of the theta-25 fermionic comparison. This closes theta 25 at two derivatives. Does not establish theta 24 through 14 or off-shell closure.',
    }
    path = out / 'report.json'
    path.with_suffix('.tmp').write_text(json.dumps(report, indent=2) + '\n')
    path.with_suffix('.tmp').replace(path)
    print(json.dumps({'passed': True, 'wall_seconds_two_runs': report['wall_seconds_two_runs']}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('root', type=Path)
    run(parser.parse_args().root)
