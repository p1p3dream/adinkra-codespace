#!/usr/bin/env python3
"""Seal the dense theta-28 ambient extension obstruction."""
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
    out = root / 'results/scalar_theta27_ambient_obstruction_v1'
    basis = root / 'results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin'
    dependency = root / 'results/h_spinor_1760_physical_join_v1/report.json'
    previous = json.loads(dependency.read_text())
    if not previous['passed']:
        raise ValueError('Basis dependency failed')
    for record in previous['sources'] + previous['artifacts'] + previous.get('historical_sources', []):
        if sha(root / record['path']) != record['sha256']:
            raise ValueError(f'Basis dependency drift: {record["path"]}')
    additional = [
        root / 'results/scalar_theta27_character_inventory_v1/report.json',
        root / 'results/scalar_theta28_weyl_extension_v1/report.json',
        root / 'results/scalar_theta28_dressed_fourform_v1/report.json',
        root / 'results/scalar_gravitino_polynomial_lift_v1/report.json',
        root / 'results/physical_curvature_chain_map_v1/report.json',
        root / 'results/physical_null_graviton_arrow_v1/report.json',
    ]
    for path in additional:
        prior = json.loads(path.read_text())
        if not prior['passed']:
            raise ValueError('Dependency failed')
        for record in prior['sources'] + prior['artifacts'] + prior.get('historical_sources', []):
            if sha(root / record['path']) != record['sha256']:
                raise ValueError(f'Dependency drift: {record["path"]}')
    export_path = root / 'results/scalar_theta27_input_exports_v1/report.json'
    export = json.loads(export_path.read_text())
    if not export['passed']:
        raise ValueError('Input export failed')
    export_artifacts = []
    for record in export['records']:
        path = root / record['path']
        if sha(path) != record['sha256']:
            raise ValueError('Export dependency drift')
        export_artifacts.append(path)
    inputs = [basis, root / 'results/physical_curvature_chain_map_v1/device_report.json.bin',
              root / 'results/scalar_gravitino_polynomial_lift_v1/device_report.json.bin',
              root / 'results/scalar_theta27_input_exports_v1/weyl.bin',
              root / 'results/scalar_theta27_input_exports_v1/fourform.bin',
              root / 'results/physical_null_graviton_arrow_v1/device_report.json.bin']
    binary = out / 'ambient_obstruction'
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
        'schema': 'scalar-theta27-ambient-obstruction-run-v1', 'passed': True,
        'wall_seconds_two_runs': time.monotonic() - started,
        'sources': records([root / p for p in (
            'cuda/scalar_theta27_ambient_obstruction.cu', 'cuda/scalar_theta29_operator_library.cuh',
            'cuda/null_offshell_closure_defect.cu',
            'cuda/physical_null_susy_closure.cu', 'cuda/physical_null_graviton_arrow.cu',
            'scripts/run_scalar_theta27_ambient_obstruction.sh')]),
        'artifacts': records(artifacts + inputs + [dependency, export_path] + additional + export_artifacts),
        'binary_sha256': sha(binary),
        'runner_path': str(Path(__file__).resolve().relative_to(root)),
        'runner_sha256': sha(Path(__file__)),
        'racecheck_scope': 'Full replay of all custom kernels; no vendor algebra kernels.',
        'arithmetic': 'Exact dense GPU restriction entries and int64 nonzero minor, with independent raw-gamma witness replay; host orchestration and serialization only.',
        'boundary': 'Complete undressed theta-27 fermionic curvature ambient-extension obstruction. Does not exclude derivative-dressed targets, other comparisons, or off-shell formulations.',
    }
    path = out / 'report.json'
    path.with_suffix('.tmp').write_text(json.dumps(report, indent=2) + '\n')
    path.with_suffix('.tmp').replace(path)
    print(json.dumps({'passed': True, 'wall_seconds_two_runs': report['wall_seconds_two_runs']}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('root', type=Path)
    run(parser.parse_args().root)
