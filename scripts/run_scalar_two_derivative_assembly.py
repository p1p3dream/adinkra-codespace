#!/usr/bin/env python3
"""Bind the all-level derivative assembly to the audited block certificates."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import time


def sha(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def run(root):
    root = root.resolve()
    out = root / 'results/scalar_two_derivative_assembly_v1'
    index_path = root / 'results/supersymmetry_volume_projector_v1/session_certificate_index.json'
    index = json.loads(index_path.read_text())
    if not index['passed'] or len(index['suites']) != 58 or not index['theta14_suites_included']:
        raise ValueError('A complete 58-suite audit is required')
    if index['full_11D_off_shell_irreducibility_proven']:
        raise ValueError('Incorrect theorem scope')
    paths = []
    for suite in index['suites']:
        directory = root / 'results' / suite['suite']
        for name, expected in [('report.json', suite['report_sha256']),
                               ('retrieval_audit.json', suite['audit_sha256'])]:
            p = directory / name
            if sha(p) != expected or not json.loads(p.read_text())['passed']:
                raise ValueError(f'Audited receipt drift: {p}')
            paths.append(p)
    for record in index['proofs']:
        p = root / record['path']
        if sha(p) != record['sha256']:
            raise ValueError(f'Proof drift: {p}')
        paths.append(p)
    snapshot = out / 'input_certificate_index.json'
    snapshot.write_bytes(index_path.read_bytes())
    paths.append(snapshot)
    binary = out / 'assembly'
    values = []
    started = None
    for mode in ('memcheck', 'synccheck', 'device', 'replay'):
        if mode == 'device':
            started = time.monotonic()
        report = out / f'{mode}_report.json'
        log = out / (f'{mode}.log' if mode in ('memcheck', 'synccheck') else f'{mode}_report.log')
        command = [str(binary), str(report)]
        if mode in ('memcheck', 'synccheck'):
            command = ['/usr/local/cuda/bin/compute-sanitizer', '--tool', mode,
                       '--error-exitcode', '99', *command]
        with log.open('w') as f:
            subprocess.run(command, check=True, cwd=root, stdout=f, stderr=subprocess.STDOUT)
        value = json.loads(report.read_text())
        if not value['passed'] or value['shared_memory_kernels'] != 0:
            raise ValueError('Device gate')
        if mode in ('memcheck', 'synccheck') and 'ERROR SUMMARY: 0 errors' not in log.read_text():
            raise ValueError('Sanitizer gate')
        values.append(value)
        paths.extend([report, Path(str(report) + '.bin'), log])
    seconds = time.monotonic() - started
    if any(value != values[0] for value in values[1:]):
        raise ValueError('Report replay mismatch')
    for mode in ('memcheck', 'synccheck', 'replay'):
        if sha(out / f'{mode}_report.json.bin') != sha(out / 'device_report.json.bin'):
            raise ValueError('Payload replay mismatch')
    records = lambda ps: [{'path': str(p.relative_to(root)), 'sha256': sha(p)} for p in ps]
    report = {
        'schema': 'scalar-two-derivative-assembly-run-v1', 'passed': True,
        'wall_seconds_two_runs': seconds,
        'sources': records([root / p for p in (
            'cuda/scalar_two_derivative_assembly.cu', 'scripts/run_scalar_two_derivative_assembly.sh',
            'docs/adynkra-11d-all-level-two-derivative-comparison-20260912.md')]),
        'artifacts': records(paths), 'binary_sha256': sha(binary),
        'runner_path': str(Path(__file__).resolve().relative_to(root)),
        'runner_sha256': sha(Path(__file__)), 'input_audited_suites': 58,
        'minimal_derivative_dressing_degree_fixed_contract': 2,
        'full_11D_off_shell_irreducibility_proven': False,
        'concurrency_validation': 'One GPU thread checks the finite assembly table in explicitly allocated device workspaces. Zero shared memory is checked. Full memcheck, synccheck, and two exact ordinary replays pass.',
        'arithmetic': 'Exact GPU binomial support counts, rational target-normalization cross products, block coverage, derivative-degree accounting, and mutation controls. Existing audited block receipts supply the full operator identities; the accompanying proof supplies covariance, locality, assembly, and the lower-bound argument.',
        'boundary': 'An optimal two-derivative polynomial ambient extension of the fixed on-shell constrained scalar comparison. This is not an off-shell formulation, raw-superfield splitting, or a theorem about arbitrary other parents.',
    }
    (out / 'report.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({'passed': True, 'wall_seconds_two_runs': seconds,
                      'minimal_derivative_dressing_degree_fixed_contract': 2}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('root', type=Path)
    run(parser.parse_args().root)
