#!/usr/bin/env python3
"""Seal either global theta-16 curvature comparison."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import time


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def run(root, family):
    root = root.resolve()
    name = 'weyl' if family == 1 else 'fourform'
    out = root / f'results/scalar_theta16_{name}_v1'
    basis = root / 'results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin'
    dependency = root / 'results/h_spinor_1760_physical_join_v1/report.json'
    previous = json.loads(dependency.read_text())
    if not previous['passed']:
        raise ValueError('Basis dependency failed')
    for record in previous['sources'] + previous['artifacts'] + previous.get('historical_sources', []):
        if sha(root / record['path']) != record['sha256']:
            raise ValueError(f'Basis dependency drift: {record["path"]}')
    additional = [root / 'results/scalar_theta17_two_derivative_fermion_v1/report.json']
    for path in additional:
        prior = json.loads(path.read_text())
        if not prior['passed']:
            raise ValueError('Dependency failed')
        for record in prior['sources'] + prior['artifacts'] + prior.get('historical_sources', []):
            if sha(root / record['path']) != record['sha256']:
                raise ValueError(f'Dependency drift: {record["path"]}')
    export_path = root / 'results/scalar_theta16_top_operator_export_v1/report.json'
    export = json.loads(export_path.read_text())
    if not export['passed']:
        raise ValueError('Input export failed')
    export_artifacts = []
    for record in export['records']:
        path = root / record['path']
        if sha(path) != record['sha256']:
            raise ValueError('Export dependency drift')
        export_artifacts.append(path)
    frozen_name = f'family{family}_order1_report.json.fit.bin'
    inputs = [basis, root / 'results/scalar_theta16_top_operator_export_v1/device_report.json.bin', root / 'results/scalar_theta16_two_derivative_probe_v1' / frozen_name]
    cross = root / f'results/scalar_theta16_frozen_crosscheck_v1/{name}_report.json'
    cross_payload = Path(str(cross) + '.fit.bin')
    if not json.loads(cross.read_text())['passed'] or sha(cross_payload) != sha(inputs[2]):
        raise ValueError('Independent frozen check failed or used another coefficient vector')
    binary = out / 'curvature'
    values, artifacts = [], []
    started = time.monotonic()
    for mode in ('device_report', 'replay_report'):
        path = out / f'{mode}.json'
        with (out / f'{mode}.log').open('w') as log:
            subprocess.run([str(binary), str(inputs[0]), str(inputs[1]), str(family), str(inputs[2]), str(path)], check=True, cwd=root,
                           stdout=log, stderr=subprocess.STDOUT)
        values.append(json.loads(path.read_text()))
        artifacts.extend([path, Path(str(path) + '.bin')])
    if not values[0]['passed'] or values[0] != values[1] or sha(artifacts[1]) != sha(artifacts[3]):
        raise ValueError('Exact replay mismatch')
    if values[0].get('family') != family:
        raise ValueError('Wrong curvature family')
    if values[0].get('shared_memory_kernels') != 0:
        raise ValueError('Shared-memory validation missing')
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
        'schema': 'scalar-theta16-curvature-run-v1', 'passed': True,
        'wall_seconds_two_runs': time.monotonic() - started, 'family': family,
        'sources': records([root / p for p in (
            'cuda/scalar_theta16_two_derivative_curvature.cu', 'cuda/scalar_theta29_operator_library.cuh',
            'cuda/scalar_theta16_reduced_source_library.cuh', 'cuda/scalar_theta28_ambient_operator_library.cuh', 'cuda/scalar_reduced_exterior_catalog.cuh',
            'cuda/null_offshell_closure_defect.cu',
            'cuda/physical_null_susy_closure.cu', 'cuda/physical_null_graviton_arrow.cu',
            'scripts/run_scalar_theta16_curvature.sh')]),
        'artifacts': records(artifacts + inputs + [dependency, export_path, cross, cross_payload] + additional + export_artifacts),
        'binary_sha256': sha(binary),
        'runner_path': str(Path(__file__).resolve().relative_to(root)),
        'runner_sha256': sha(Path(__file__)),
        'concurrency_validation': 'Every launched kernel is checked to use zero static shared memory; no dynamic shared allocation. Full replay of every reduced-sector source and coefficient under memcheck and synccheck, unique output-slot ownership and atomic counters, plus two exact replays. The accompanying boost lemma supplies the mathematical completeness of the reduction.',
        'arithmetic': 'Exact GPU integer construction on all 14400 radical-degree-two sources and every determining target coordinate, with structural gamma-mask support. Seven-prime modular arithmetic with 118-bit frozen coefficients and device-gated 40-bit signed-64 seeds, integer residual bound below 2^185 and device-checked prime product above 2^206; zero coefficient families skipped, independent sorted exterior and direct mixed-action controls, and target/one-body mutations. Host orchestration and serialization only.',
        'boundary': 'Constructs a two-derivative polynomial ambient extension of the fixed theta-16 constrained curvature comparison. Other levels and full off-shell irreducibility are not proved by this receipt.',
    }
    path = out / 'report.json'
    path.with_suffix('.tmp').write_text(json.dumps(report, indent=2) + '\n')
    path.with_suffix('.tmp').replace(path)
    print(json.dumps({'passed': True, 'wall_seconds_two_runs': report['wall_seconds_two_runs']}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('root', type=Path)
    parser.add_argument('--family', type=int, choices=(0, 1), required=True)
    args = parser.parse_args()
    run(args.root, args.family)
