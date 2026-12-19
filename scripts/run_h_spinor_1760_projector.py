#!/usr/bin/env python3
"""Replay and bind the explicit Lorentz gamma-traceless projector."""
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
    out = root / 'results/h_spinor_1760_projector_v1'
    out.mkdir(parents=True, exist_ok=True)
    binary = out / 'projector'
    started = time.monotonic()
    results = []
    for name in ('device_report', 'replay_report'):
        path = out / f'{name}.json'
        with (out / f'{name}.log').open('w') as log:
            subprocess.run([str(binary), str(path)], cwd=root, stdout=log,
                           stderr=subprocess.STDOUT, check=True)
        results.append(json.loads(path.read_text()))
    for key in results[0]:
        if key not in ('build_and_annihilation_ms', 'selected_block') and results[0][key] != results[1][key]:
            raise ValueError('Projector exact replay mismatch')
    if not results[0]['passed'] or results[0]['gamma_traceless_projector_rank'] != 1760:
        raise ValueError('Projector gate')
    preceding = root / 'results/ph_null_remainder_v1/report.json'
    report = {
        'schema': 'h-spinor-1760-projector-run-v1', 'passed': True,
        'wall_seconds_two_runs': time.monotonic() - started,
        'source_sha256': sha(root / 'cuda/h_spinor_1760_projector.cu'),
        'runner_sha256': sha(Path(__file__)), 'binary_sha256': sha(binary),
        'motivation_report_sha256': sha(preceding),
        'artifacts': [{'path': str((out / f'{name}.json').relative_to(root)),
                       'sha256': sha(out / f'{name}.json')} for name in ('device_report', 'replay_report')],
        'next_operator_identity': 'For tracefree T=D h: T=(B Gamma T)/13 + P_1760 T. This restores the algebraic h-row target space, not full SUSY closure.',
        'next_required_checks': ['join the Clifford convention to the pinned physical gamma basis',
                                 'specify gauge and auxiliary constraints on the added 1760 field',
                                 'test the next supercharge arrows and closure, not just the h-row identity'],
        'not_a_SUSY_splitting_certificate': True,
    }
    tmp = out / 'report.json.tmp'
    tmp.write_text(json.dumps(report, indent=2) + '\n')
    tmp.replace(out / 'report.json')
    print(json.dumps({'passed': True, 'Lorentz_projector_rank': 1760,
                      'wall_seconds_two_runs': report['wall_seconds_two_runs']}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('root', type=Path)
    run(parser.parse_args().root)
