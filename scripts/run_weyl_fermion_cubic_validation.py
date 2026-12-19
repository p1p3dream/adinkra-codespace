#!/usr/bin/env python3
"""Replay and sanitize every cubic W-to-F stage without claiming a new seal."""
import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def write(path, value):
    temporary = path.with_suffix(path.suffix + '.tmp')
    temporary.write_text(json.dumps(value, indent=2) + '\n')
    temporary.replace(path)


def main(root):
    root = root.resolve()
    out = root / 'results/weyl_fermion_cubic_validation_v1'
    out.mkdir(exist_ok=True)
    bottom = root / 'results/weyl_fermion_cubic_bottom_stream_v1/probe_optimized'
    tail = root / 'results/weyl_fermion_cubic_tail_probe_v1/probe_tensor_final'
    index = root / 'results/supersymmetry_volume_projector_v1/session_certificate_index.json'
    prior = json.loads(index.read_text())
    if not prior['passed'] or len(prior['suites']) != 83:
        raise ValueError('Expected complete 83-suite checkpoint')
    if prior['full_11D_off_shell_irreducibility_proven']:
        raise ValueError('Incorrect theorem scope')
    snapshot = out / 'input_certificate_index.json'
    if snapshot.exists() and snapshot.read_bytes() != index.read_bytes():
        raise ValueError('Existing checkpoint differs')
    snapshot.write_bytes(index.read_bytes())
    paths = [bottom, tail, root / 'cuda/weyl_fermion_cubic_bottom_stream.cu',
             root / 'cuda/weyl_fermion_cubic_tensor_probe.cu', Path(__file__).resolve()]
    provenance = {str(p.relative_to(root)): sha(p) for p in paths}
    counts = [3025, 9075, 18150, 25410, 25410, 18150, 9075, 3025, 605]
    chunks = [128, 32, 32, 32, 32, 64, 64, 64, 64]
    stages = []
    started = time.monotonic()
    for mode in ('memcheck', 'synccheck', 'device', 'replay'):
        for level, count in enumerate(counts):
            report = out / f'{mode}_level{level}.json'
            payload = Path(str(report) + '.bin')
            log = out / f'{mode}_level{level}.log'
            if report.exists() or payload.exists() or log.exists():
                raise ValueError(f'Refusing to overwrite a previous run: {report}')
            if level == 0:
                command = [str(bottom), str(root), str(report), '187', '0', str(count)]
            else:
                previous = out / f'{mode}_level{level-1}.json.bin'
                command = [str(tail), str(root), str(previous), str(report),
                           str(level), '0', str(count)]
            if mode in ('memcheck', 'synccheck'):
                command = ['/usr/local/cuda/bin/compute-sanitizer', '--tool', mode,
                           '--error-exitcode', '99', *command]
            environment = {**os.environ, 'WF_CUBIC_CHUNK': str(chunks[level])}
            write(out / 'progress.json', {
                'mode': mode, 'level': level, 'source_columns': count,
                'state': 'waiting_for_gpu_lock', 'completed': stages,
                'prototype_validation_only': True,
            })
            with (root / 'results/scalar_source_certificate_queue/queue.lock').open('w') as lock:
                fcntl.flock(lock, fcntl.LOCK_EX)
                write(out / 'progress.json', {
                    'mode': mode, 'level': level, 'source_columns': count,
                    'state': 'running', 'completed': stages,
                    'prototype_validation_only': True,
                })
                stage_start = time.monotonic()
                with log.open('w') as stream:
                    subprocess.run(command, cwd=root, env=environment, check=True,
                                   stdout=stream, stderr=subprocess.STDOUT)
                seconds = time.monotonic() - stage_start
            value = json.loads(report.read_text())
            if not value['passed'] or value['first'] != 0 or value['columns'] != count:
                raise ValueError('Incomplete device coverage')
            if mode in ('memcheck', 'synccheck'):
                if 'ERROR SUMMARY: 0 errors' not in log.read_text():
                    raise ValueError('Missing clean sanitizer summary')
            digest = sha(payload)
            if mode != 'memcheck':
                original = out / f'memcheck_level{level}.json.bin'
                baseline = next(s for s in stages if s['mode'] == 'memcheck' and s['level'] == level)
                if digest != baseline['payload_sha256']:
                    raise ValueError('Payload replay mismatch')
                if value != json.loads((out / f'memcheck_level{level}.json').read_text()):
                    raise ValueError('Report replay mismatch')
                # Only replace this run's newly created duplicate after exact hash equality.
                temporary = payload.with_suffix('.deduplicated')
                os.link(original, temporary)
                temporary.replace(payload)
            stages.append({'mode': mode, 'level': level, 'source_columns': count,
                           'wall_seconds': seconds, 'payload_sha256': digest,
                           'report_sha256': sha(report), 'log_sha256': sha(log),
                           'payload_bytes': payload.stat().st_size})
            write(out / 'progress.json', {'state': 'stage_passed', 'completed': stages,
                                         'prototype_validation_only': True})
            print(json.dumps(stages[-1]), flush=True)
    if provenance != {str(p.relative_to(root)): sha(p) for p in paths}:
        raise ValueError('Source or binary drift during validation')
    write(out / 'validation_report.json', {
        'passed': True, 'wall_seconds': time.monotonic() - started,
        'stages': stages, 'source_and_binary_hashes': provenance,
        'input_checkpoint_sha256': sha(snapshot),
        'full_size_memcheck_and_synccheck': True,
        'all_four_mode_payloads_identical': True,
        'prototype_validation_only': True, 'new_suite_sealed': False,
        'full_11D_off_shell_irreducibility_proven': False,
    })


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('root', type=Path)
    main(parser.parse_args().root)
