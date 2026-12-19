#!/usr/bin/env python3
"""Recover completed validation receipts and verified hardlinked replay payloads."""
import hashlib
import json
import os
from pathlib import Path
import shlex
import subprocess


ROOT = Path(__file__).resolve().parent.parent
REMOTE = '/home/brandon/adinkra-codespace-fixed18-canary'
SSH = ['ssh', '-o', 'BatchMode=yes', '-o', 'ConnectTimeout=20',
       '-o', 'ServerAliveInterval=5', '-o', 'ServerAliveCountMax=2',
       '-o', 'ControlMaster=no', '-o', 'ControlPath=none', '-o', 'IPQoS=none',
       'brandon@192.168.68.71']
FAMILIES = {'weyl_fermion_cubic_validation_v1': 9,
            'weyl_fourform_quartic_validation_v1': 6}
MODES = ('memcheck', 'synccheck', 'device', 'replay')


def remote(command):
    return subprocess.check_output(
        [*SSH, 'cd ' + shlex.quote(REMOTE) + '; ' + command])


def main():
    # Reading the final report fails closed while either family is unfinished.
    validations = {}
    paths = []
    for family, count in FAMILIES.items():
        folder = 'results/' + family
        report = folder + '/validation_report.json'
        value = json.loads(remote('cat ' + shlex.quote(report)))
        for key in ('passed', 'full_size_memcheck_and_synccheck',
                    'all_four_mode_payloads_identical'):
            if value.get(key) is not True:
                raise ValueError('Incomplete validation: ' + family)
        stages = value['stages']
        expected = {(mode, level) for mode in MODES for level in range(count)}
        if len(stages) != len(expected) or {(s['mode'], s['level']) for s in stages} != expected:
            raise ValueError('Missing or duplicated stages: ' + family)
        validations[family] = value
        paths.extend([report, folder + '/input_certificate_index.json',
                      folder + '/progress.json', folder + '/run.log'])
        for stage in stages:
            stem = folder + '/' + stage['mode'] + '_level' + str(stage['level'])
            paths.extend([stem + '.json', stem + '.log'])
    producer = subprocess.Popen(
        [*SSH, 'cd ' + shlex.quote(REMOTE) + '; tar -cf - ' + shlex.join(paths)],
        stdout=subprocess.PIPE)
    try:
        subprocess.run(['tar', '-xf', '-', '-C', str(ROOT)],
                       stdin=producer.stdout, check=True)
    finally:
        producer.stdout.close()
    if producer.wait():
        raise ValueError('Receipt transfer failed')

    cache = {}

    def sha(path):
        st = path.stat()
        key = (st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns)
        if key not in cache:
            with path.open('rb') as stream:
                cache[key] = hashlib.file_digest(stream, 'sha256').hexdigest()
        return cache[key]

    def check(path, digest):
        if sha(path) != digest:
            raise ValueError('Local artifact mismatch: ' + str(path))

    receipts = []
    for family, value in validations.items():
        folder = ROOT / 'results' / family
        if json.loads((folder / 'validation_report.json').read_text()) != value:
            raise ValueError('Final report changed during retrieval')
        check(folder / 'input_certificate_index.json', value['input_checkpoint_sha256'])
        for name, digest in value['source_and_binary_hashes'].items():
            check(ROOT / name, digest)
        for stage in value['stages']:
            stem = stage['mode'] + '_level' + str(stage['level'])
            report = folder / (stem + '.json')
            log = folder / (stem + '.log')
            check(report, stage['report_sha256'])
            check(log, stage['log_sha256'])
            if not json.loads(report.read_text())['passed']:
                raise ValueError('Failed stage report')
            if stage['mode'] in ('memcheck', 'synccheck') and 'ERROR SUMMARY: 0 errors' not in log.read_text():
                raise ValueError('Missing sanitizer summary')
            canonical = folder / ('memcheck_level' + str(stage['level']) + '.json.bin')
            check(canonical, stage['payload_sha256'])
            if canonical.stat().st_size != stage['payload_bytes']:
                raise ValueError('Payload byte-count mismatch')
            payload = folder / (stem + '.json.bin')
            if payload.exists():
                check(payload, stage['payload_sha256'])
            else:
                os.link(canonical, payload)
            receipts.append({'path': str(payload.relative_to(ROOT)),
                             'sha256': stage['payload_sha256'],
                             'bytes': stage['payload_bytes']})
        print(f'{family}: all {len(value["stages"])} stage receipts and payloads verified', flush=True)
    out = ROOT / 'results/complete_higher_susy_action_preflight_v1/validation_retrieval.json'
    result = {'passed': True, 'role': 'File integrity and completed-stage recovery only',
              'new_mathematical_certificate': False, 'payloads': receipts}
    temporary = out.with_suffix('.json.tmp')
    temporary.write_text(json.dumps(result, indent=2) + '\n')
    temporary.replace(out)


if __name__ == '__main__':
    main()
