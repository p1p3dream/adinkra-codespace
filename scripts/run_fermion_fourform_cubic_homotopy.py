#!/usr/bin/env python3
"""Seal the complete F-to-G cubic closure homotopy."""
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
    out = root / 'results/fermion_fourform_cubic_homotopy_v1'
    index_path = root / 'results/supersymmetry_volume_projector_v1/session_certificate_index.json'
    index = json.loads(index_path.read_text())
    if not index['passed'] or len(index['suites']) != 81 or not index['cubic_charge_orbits_suite_included']:
        raise ValueError('A complete 81-suite audit is required')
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
    binary = out / 'fg_cubic'
    inputs = [root / 'results' / suite / 'device_report.json.bin' for suite in (
        'fermion_finite_gauge_resolution_v1', 'fermion_fourform_susy_chain_v1',
        'fourform_quadratic_closure_homotopy_v1', 'weyl_fourform_quadratic_homotopy_v1',
        'fermion_quadratic_closure_homotopy_v1', 'fourform_finite_seed_homotopy_v1',
        'higher_charge_orbits_v1')]
    inputs.append(root / 'results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin')
    paths.extend(inputs)
    values = []
    started = None
    for mode in ('memcheck', 'synccheck', 'device', 'replay'):
        if mode == 'device':
            started = time.monotonic()
        report = out / f'{mode}_report.json'
        log = out / (f'{mode}.log' if mode in ('memcheck', 'synccheck') else f'{mode}_report.log')
        command = [str(binary), str(root), str(report), '187']
        if mode in ('memcheck', 'synccheck'):
            command = ['/usr/local/cuda/bin/compute-sanitizer', '--tool', mode,
                       '--error-exitcode', '99', *command]
        with log.open('w') as f:
            subprocess.run(command, check=True, cwd=root, stdout=f, stderr=subprocess.STDOUT)
        value = json.loads(report.read_text())
        if not value['passed'] or value['custom_shared_memory_kernels'] != 0:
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
    seen = set()
    def dependencies(path):
        if path in seen:
            return
        seen.add(path)
        for line in path.read_text().splitlines():
            if line.startswith('#include "'):
                dependencies(path.parent / line.split('"')[1])
    dependencies(root / 'cuda/fermion_fourform_cubic_homotopy.cu')
    paths.extend(sorted(seen))
    records = lambda ps: [{'path': str(p.relative_to(root)), 'sha256': sha(p)} for p in ps]
    report = {
        'schema': 'fermion-fourform-cubic-homotopy-run-v1', 'passed': True,
        'wall_seconds_two_runs': seconds,
        'sources': records([root / p for p in (
            'cuda/fermion_fourform_cubic_homotopy.cu', 'scripts/run_fermion_fourform_cubic_homotopy.sh',
            'docs/adynkra-11d-fermion-fourform-cubic-homotopy-20260912.md')]),
        'artifacts': records(paths), 'binary_sha256': sha(binary),
        'runner_path': str(Path(__file__).resolve().relative_to(root)),
        'runner_sha256': sha(Path(__file__)), 'input_audited_suites': 81,
        'complete_fermion_fourform_A3_block': True, 'full_A2_exported': True, 'homological_levels_checked': 7, 'homotopy_matrices_exported': 6, 'full_A3_exported': False, 'full_A1_chain_map_exported': True, 'full_higher_susy_action_exported': False,
        'full_11D_off_shell_irreducibility_proven': False,
        'concurrency_validation': 'Custom kernels have checked zero shared memory and atomic counters or unique output ownership. cuBLAS library kernels are covered by full memcheck and synccheck. Complete reports and payloads replay identically.',
        'arithmetic': 'Complete finite-subgroup cubic reconstruction, bounded-integer FP64 products, sparse exact charge convolution, all constant Koszul lifts and source projections, every residual coefficient including the terminal level, checked int64 arithmetic and export.',
        'boundary': 'All six F-to-G A3 maps and the terminal residual are complete. The W-to-F A3 block, A4, closure through charge degree six and off-shell completion remain unfinished.',
    }
    (out / 'report.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({'passed': True, 'wall_seconds_two_runs': seconds,
                      'complete_fermion_fourform_A3_block': True, 'full_A2_exported': True, 'homological_levels_checked': 7, 'homotopy_matrices_exported': 6, 'full_A3_exported': False, 'full_A1_chain_map_exported': True, 'full_higher_susy_action_exported': False}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('root', type=Path)
    run(parser.parse_args().root)
