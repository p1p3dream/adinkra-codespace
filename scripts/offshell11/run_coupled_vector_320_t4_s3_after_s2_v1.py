#!/usr/bin/env python3
"""Start the s3 selected defect after the s2 selected defect exits."""

import json
import os
import signal
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
S2_SUPERVISOR = 2053087
K5_RUNNERS = (2028553, 2033397, 2035807, 2036430, 2039387)
S2_SELECTED = BASE/'coupled_vector_320_t4_s2_selected_defect_v1.json'
S3_SELECTED = BASE/'coupled_vector_320_t4_s3_selected_defect_v1.json'


def alive(pid):
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    stat = Path(f'/proc/{pid}/stat')
    return stat.exists() and stat.read_text().split(') ', 1)[1][0] != 'Z'


def children(pid):
    path = Path(f'/proc/{pid}/task/{pid}/children')
    try:
        return [int(value) for value in path.read_text().split()]
    except FileNotFoundError:
        return []


def main():
    deadline = time.monotonic()+36*3600
    while alive(S2_SUPERVISOR):
        assert time.monotonic() < deadline, 's2 selected wait exceeded 36 hours'
        print('WAIT s2 selected supervisor', S2_SUPERVISOR, flush=True)
        time.sleep(120)
    if S2_SELECTED.exists():
        print('S2 selected defect sealed', json.loads(S2_SELECTED.read_text())['passed'], flush=True)
    else:
        print('S2 selected defect absent; continuing to independent s3 defect', flush=True)
    if S3_SELECTED.exists():
        assert json.loads(S3_SELECTED.read_text())['passed']
        print('S3 selected defect already sealed', flush=True)
        return
    held = []
    try:
        for pid in K5_RUNNERS:
            if alive(pid):
                os.kill(pid, signal.SIGSTOP)
                held.append(pid)
                print('HELD k5 runner', pid, flush=True)
        deadline = time.monotonic()+3600
        while any(alive(child) for pid in held for child in children(pid)):
            assert time.monotonic() < deadline, 'k5 children did not clear within one hour'
            print('WAIT k5 children',
                  [(pid, [child for child in children(pid) if alive(child)])
                   for pid in held], flush=True)
            time.sleep(30)
        script = Path(__file__).resolve().parent/'direct_splitting_coupled_vector_320_t4_s3_selected_defect_v1.py'
        print('RUN s3 selected defect', flush=True)
        subprocess.run([sys.executable, '-u', str(script)], cwd=ROOT, check=True)
        assert S3_SELECTED.exists() and json.loads(S3_SELECTED.read_text())['passed']
        print('SEALED s3 selected defect', flush=True)
    finally:
        for pid in held:
            if alive(pid):
                os.kill(pid, signal.SIGCONT)
                print('RESUMED k5 runner', pid, flush=True)


if __name__ == '__main__':
    main()
