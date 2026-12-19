#!/usr/bin/env python3
"""Bind the device physical join to the recovered historical source revision."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import time

PINNED = {
    'eleven_dimensional_majorana.rs': '14ce0d232b5dcc71dee945dda69dd93ce22787267d3e8f3bad6ae17c3a15c782',
    'eleven_dimensional_clifford.rs': '1491f3ee221f05d962d77544150522c386e386d41f02fca86aa2b80a7d311d19',
}


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def run(root):
    root = root.resolve()
    out = root / 'results/h_spinor_1760_physical_join_v1'
    for name, expected in PINNED.items():
        if sha(out / 'source_snapshot' / name) != expected:
            raise ValueError('Historical source drift')
    binary = out / 'physical_join'
    started = time.monotonic()
    results = []
    for name in ('device_report', 'replay_report'):
        path = out / f'{name}.json'
        with (out / f'{name}.log').open('w') as log:
            subprocess.run([str(binary), str(path)], cwd=root, stdout=log,
                           stderr=subprocess.STDOUT, check=True)
        results.append(json.loads(path.read_text()))
    if not results[0]['passed'] or results[0] != results[1]:
        raise ValueError('Join exact replay mismatch')
    if sha(out / 'device_report.json.basis.bin') != sha(out / 'replay_report.json.basis.bin'):
        raise ValueError('Basis payload replay mismatch')
    names = ['device_report.json', 'replay_report.json',
             'device_report.json.basis.bin', 'replay_report.json.basis.bin']
    report = {
        'schema': 'h-spinor-1760-physical-join-run-v1', 'passed': True,
        'wall_seconds_two_runs': time.monotonic() - started,
        'historical_revision': '6a39a5e5876bad61d7042c1fca56f882dcbe001c',
        'historical_sources': [{'path': str((out / 'source_snapshot' / n).relative_to(root)),
                                'sha256': h} for n, h in PINNED.items()],
        'sources': [{'path': p, 'sha256': sha(root / p)} for p in
                    ['cuda/h_spinor_1760_physical_join.cu', 'cuda/h_spinor_1760_projector.cu',
                     'scripts/run_h_spinor_1760_physical_join.py']],
        'binary_sha256': sha(binary),
        'artifacts': [{'path': str((out / n).relative_to(root)), 'sha256': sha(out / n)} for n in names],
        'payload_format': 'H1760MJ1; row-major S[32,32] Gaussian i32 pairs; 2Sinv same; Gamma_upper[11,32,32] i8; C[32,32] i8',
        'comparison': 'P_M (W_lower tensor Sinv) = (W_lower tensor Sinv) P_E on the entire symmetric tensor-spinor ambient',
        'normalization_boundary': 'The actual D_lower h variable requires the C inverse spinor-index conversion. This is not a full Q_hpsi export normalization replay.',
        'supersymmetry_closure_tested': False,
    }
    tmp = out / 'report.json.tmp'
    tmp.write_text(json.dumps(report, indent=2) + '\n')
    tmp.replace(out / 'report.json')
    print(json.dumps({'passed': True, 'projector_entries_compared': results[0]['projector_entries_compared'],
                      'wall_seconds_two_runs': report['wall_seconds_two_runs']}))


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('root', type=Path)
    run(p.parse_args().root)
