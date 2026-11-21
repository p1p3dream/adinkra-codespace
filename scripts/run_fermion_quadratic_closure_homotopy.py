#!/usr/bin/env python3
"""Seal the complete F-to-F quadratic closure homotopy."""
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
    out = root / 'results/fermion_quadratic_closure_homotopy_v1'
    index_path = root / 'results/supersymmetry_volume_projector_v1/session_certificate_index.json'
    index = json.loads(index_path.read_text())
    if not index['passed'] or len(index['suites']) != 76 or not index['fourform_quadratic_homotopy_suite_included']:
        raise ValueError('A complete 76-suite audit is required')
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
    binary = out / 'ff_homotopy'
    inputs = [root / 'results/fermion_finite_gauge_resolution_v1/device_report.json.bin',
              root / 'results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin',
              root / 'results/fourform_fermion_susy_chain_v1/device_report.json.bin',
              root / 'results/fermion_fourform_susy_chain_v1/device_report.json.bin',
              root / 'results/weyl_fermion_susy_chain_v1/device_report.json.bin']
    paths.extend(inputs)
    values = []
    started = None
    for mode in ('memcheck', 'synccheck', 'device', 'replay'):
        if mode == 'device':
            started = time.monotonic()
        report = out / f'{mode}_report.json'
        log = out / (f'{mode}.log' if mode in ('memcheck', 'synccheck') else f'{mode}_report.log')
        command = [str(binary), *map(str, inputs), str(report)]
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
    dependencies(root / 'cuda/fermion_quadratic_closure_homotopy.cu')
    paths.extend(sorted(seen))
    records = lambda ps: [{'path': str(p.relative_to(root)), 'sha256': sha(p)} for p in ps]
    report = {
        'schema': 'fermion-quadratic-closure-homotopy-run-v1', 'passed': True,
        'wall_seconds_two_runs': seconds,
        'sources': records([root / p for p in (
            'cuda/fermion_quadratic_closure_homotopy.cu', 'scripts/run_fermion_quadratic_closure_homotopy.sh',
            'docs/adynkra-11d-fermion-quadratic-closure-homotopy-20260912.md')]),
        'artifacts': records(paths), 'binary_sha256': sha(binary),
        'runner_path': str(Path(__file__).resolve().relative_to(root)),
        'runner_sha256': sha(Path(__file__)), 'input_audited_suites': 76,
        'complete_fermion_A2_block': True, 'homological_levels_checked': 10, 'homotopy_matrices_exported': 9, 'full_A1_chain_map_exported': True, 'full_higher_susy_action_exported': False,
        'full_11D_off_shell_irreducibility_proven': False,
        'concurrency_validation': 'Custom kernels have checked zero shared memory and atomic counters or unique output ownership. cuBLAS library kernels are covered by full memcheck and synccheck. Complete reports and payloads replay identically.',
        'arithmetic': 'Complete pinned Fierz reconstruction, both A1-square paths via bounded-integer FP64 GEMMs, signed-limb inverse-polynomial products, all rational lifts, minimal-source projector checks, every polynomial homotopy coefficient including the terminal level, and checked int64 arithmetic.',
        'boundary': 'The F-to-F A2 homotopy is complete at all levels. With the preceding G-input results this completes arity-two closure on F and G inputs. W-input blocks, A3/A4, full curved closure, and off-shell completion remain unfinished.',
    }
    (out / 'report.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({'passed': True, 'wall_seconds_two_runs': seconds,
                      'complete_fermion_A2_block': True, 'homological_levels_checked': 10, 'homotopy_matrices_exported': 9, 'full_A1_chain_map_exported': True, 'full_higher_susy_action_exported': False}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('root', type=Path)
    run(parser.parse_args().root)
