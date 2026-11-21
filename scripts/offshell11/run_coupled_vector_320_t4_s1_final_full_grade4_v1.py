#!/usr/bin/env python3
"""Continue the full fourth-grade correction after the defect is sealed."""

import json
import os
import signal
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
SCRIPT = Path(__file__).resolve().parent
DEFECT_WATCHER = 2049748
K5_RUNNERS = (2028553, 2033397, 2035807, 2036430, 2039387)
DEFECT = BASE/'coupled_vector_320_t4_s1_grade4_full_defect_v1.json'
OUT = BASE/'coupled_vector_320_t4_s1_grade4_final_full_reduce_v1.json'
LANES = (((0, 3), (8, 12), (16, 20), (24, 28)),
         ((3, 8), (12, 16), (20, 24), (28, 32)))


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


def run(script, *args):
    command = [sys.executable, '-u', str(SCRIPT/script), *map(str, args)]
    print('RUN', *command, flush=True)
    subprocess.run(command, cwd=ROOT, check=True)


def receipt(branch, start, stop):
    stem = (f'coupled_vector_320_t4_s1_grade4_final_'
            f'k4_{branch}_{start}_{stop}_full_v1')
    path = BASE/f'{stem}.json'
    if not path.exists():
        return False
    report = json.loads(path.read_text())
    assert report['passed'] and (ROOT/report['payload']).exists(), path
    return True


def lane(groups):
    for start, stop in groups:
        if not receipt('84n', start, stop):
            run('direct_splitting_coupled_vector_320_t4_s1_grade4_final_full_group_v1.py',
                4, '84n', start, stop)
        assert receipt('84n', start, stop)
    print('SEALED lane', groups, flush=True)


def main():
    deadline = time.monotonic()+24*3600
    while alive(DEFECT_WATCHER):
        assert time.monotonic() < deadline, 'full-defect wait exceeded 24 hours'
        print('WAIT full grade-four defect', DEFECT_WATCHER, flush=True)
        time.sleep(60)
    if not DEFECT.exists():
        print('SKIP full correction: full defect was not sealed', flush=True)
        return
    assert json.loads(DEFECT.read_text())['passed']
    if OUT.exists():
        print('FINAL reduction already exists', json.loads(OUT.read_text())['passed'], flush=True)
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
        for copy in (0, 1):
            if not receipt('vector_scalar', copy, copy+1):
                run('direct_splitting_coupled_vector_320_t4_s1_grade4_final_full_group_v1.py',
                    4, 'vector_scalar', copy, copy+1)
        with ThreadPoolExecutor(max_workers=2) as pool:
            futures = [pool.submit(lane, groups) for groups in LANES]
            for future in futures:
                future.result()
        run('direct_splitting_coupled_vector_320_t4_s1_grade4_final_full_reduce_v1.py')
        report = json.loads(OUT.read_text())
        print('RESULT full grade-four', report['passed'], flush=True)
    finally:
        for pid in held:
            if alive(pid):
                os.kill(pid, signal.SIGCONT)
                print('RESUMED k5 runner', pid, flush=True)
    print('DONE', flush=True)


if __name__ == '__main__':
    main()
