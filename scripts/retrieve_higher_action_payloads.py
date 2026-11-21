#!/usr/bin/env python3
"""Retrieve immutable completed memory-check payloads without duplicate copies."""
import hashlib
import json
from pathlib import Path
import shlex
import shutil
import subprocess
import time

root = Path(__file__).resolve().parent.parent
remote = '/home/brandon/adinkra-codespace-fixed18-canary'
ssh = ['ssh', '-o', 'BatchMode=yes', '-o', 'ConnectTimeout=5',
       '-o', 'ServerAliveInterval=5', '-o', 'ServerAliveCountMax=2',
       '-o', 'ControlMaster=no', '-o', 'ControlPath=none', '-o', 'IPQoS=none',
       'brandon@192.168.68.71']
zstd = '/opt/homebrew/bin/zstd'


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


for family, count in [('weyl_fermion_cubic_validation_v1', 9),
                      ('weyl_fourform_quartic_validation_v1', 6)]:
    folder = root / 'results' / family
    state = json.loads((folder / 'progress.json').read_text())
    stages = [s for s in state['completed'] if s['mode'] == 'memcheck']
    if {s['level'] for s in stages} != set(range(count)):
        raise ValueError('Incomplete local memory-check receipt inventory')
    for stage in stages:
        dest = folder / f'memcheck_level{stage["level"]}.json.bin'
        expected = stage['payload_sha256']
        if dest.exists():
            if dest.stat().st_size != stage['payload_bytes'] or sha(dest) != expected:
                raise ValueError(f'Existing payload mismatch: {dest}')
            print(json.dumps({'path': str(dest.relative_to(root)), 'already_verified': True}), flush=True)
            continue
        if shutil.disk_usage(root).free < stage['payload_bytes'] + 6 * 2**30:
            raise ValueError('Preserving at least 6 GiB local free space')
        partial = dest.with_suffix(dest.suffix + '.retrieving')
        if partial.exists():
            raise ValueError(f'Preserve partial download for inspection: {partial}')
        path = remote + '/' + str(dest.relative_to(root))
        command = 'nice -n 19 zstd -q -1 -c -- ' + shlex.quote(path)
        start = time.monotonic()
        producer = subprocess.Popen([*ssh, command], stdout=subprocess.PIPE)
        with partial.open('xb') as stream:
            consumer = subprocess.run([zstd, '-q', '-d', '-c'], stdin=producer.stdout, stdout=stream)
        producer.stdout.close()
        status = producer.wait()
        if status or consumer.returncode:
            raise ValueError(f'Transfer failed, preserved partial: {partial}')
        if partial.stat().st_size != stage['payload_bytes'] or sha(partial) != expected:
            raise ValueError(f'Transferred payload mismatch: {partial}')
        partial.rename(dest)
        print(json.dumps({'path': str(dest.relative_to(root)), 'bytes': stage['payload_bytes'],
                          'sha256': expected, 'wall_seconds': time.monotonic() - start}), flush=True)
