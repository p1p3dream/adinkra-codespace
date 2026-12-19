#!/usr/bin/env python3
"""Seal the zero theta-14 constrained Weyl target."""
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
    out = root / 'results/scalar_theta14_zero_weyl_v1'
    helper_path = root / 'results/scalar_theta14_top_operator_export_v1/report.json'
    helper = json.loads(helper_path.read_text())
    if not helper['passed']:
        raise ValueError('Helper failed')
    paths = [helper_path]
    for record in helper['records']:
        p = root / record['path']
        if sha(p) != record['sha256']:
            raise ValueError(f'Helper drift: {p}')
        paths.append(p)
    binary = out / 'zero_weyl'
    inputs = [root / 'results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin',
              root / 'results/scalar_theta14_top_operator_export_v1/device_report.json.bin']
    values = []
    started = None
    for mode in ('memcheck', 'synccheck', 'device', 'replay'):
        if mode == 'device':
            started = time.monotonic()
        report_name = mode + '_report'
        report = out / f'{report_name}.json'
        log = out / (f'{mode}.log' if mode in ('memcheck', 'synccheck') else f'{report_name}.log')
        command = [str(binary), *map(str, inputs), str(report)]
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
    digest = sha(out / 'device_report.json.bin')
    for mode in ('memcheck', 'synccheck', 'replay'):
        if sha(out / f'{mode}_report.json.bin') != digest:
            raise ValueError('Payload replay mismatch')
    records = lambda ps: [{'path': str(p.relative_to(root)), 'sha256': sha(p)} for p in ps]
    report = {
        'schema': 'theta14-zero-weyl-run-v1', 'passed': True,
        'wall_seconds_two_runs': seconds,
        'sources': records([root / p for p in (
            'cuda/scalar_theta14_zero_weyl.cu', 'cuda/scalar_theta14_reduced_source_library.cuh',
            'cuda/scalar_reduced_exterior_catalog.cuh', 'scripts/run_scalar_theta14_zero_weyl.sh')]),
        'artifacts': records(paths + inputs), 'binary_sha256': sha(binary),
        'runner_path': str(Path(__file__).resolve().relative_to(root)),
        'runner_sha256': sha(Path(__file__)),
        'concurrency_validation': 'All launched kernels have checked zero shared memory, no dynamic shared allocation, and atomic counters or unique output ownership. Full memcheck, synccheck, and matching ordinary replays.',
        'arithmetic': 'Exact GPU integer zero test on all 120 radical-degree-two source elements and every determining Weyl coordinate, with independent coverage counts and unit-coefficient mutations. Host compilation, orchestration, IO, serialization, and hashing only.',
        'boundary': 'The fixed theta-14 constrained Weyl target is identically zero on the punctured null cone by the accompanying completeness proof. The zero ambient operator extends it. This is not full off-shell irreducibility.',
    }
    (out / 'report.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({'passed': True, 'wall_seconds_two_runs': seconds}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('root', type=Path)
    run(parser.parse_args().root)
