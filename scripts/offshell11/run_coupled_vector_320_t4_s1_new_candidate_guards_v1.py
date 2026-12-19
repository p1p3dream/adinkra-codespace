#!/usr/bin/env python3
"""Bounded-memory continuation of the new grade-three/four candidate guards."""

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
ACTIVE_K4_RUNNERS = (2045391, 2045394)
HELD_K5_RUNNERS = (2028553, 2033397, 2035807, 2036430, 2039387)
K3_126 = ((0, 5), (5, 10), (10, 15), (15, 20), (20, 23))
K4_84N = ((0, 3), (3, 8), (8, 12), (12, 16),
          (16, 20), (20, 24), (24, 28))


def alive(pid):
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    stat = Path(f'/proc/{pid}/stat')
    return stat.exists() and stat.read_text().split(') ', 1)[1][0] != 'Z'


def run(script, *args):
    command = [sys.executable, '-u', str(SCRIPT/script), *map(str, args)]
    print('RUN', *command, flush=True)
    subprocess.run(command, cwd=ROOT, check=True)


def receipt(stem):
    path = BASE/f'{stem}.json'
    if not path.exists():
        return False
    report = json.loads(path.read_text())
    assert report['passed'] and (ROOT/report['payload']).exists(), path
    return True


def grade3_stem(k, branch, start, stop):
    return (f'coupled_vector_320_t4_s1_grade3_new_candidate_'
            f'k{k}_{branch}_{start}_{stop}_full_v1')


def grade4_stem(k, branch, start, stop):
    return (f'coupled_vector_320_t4_s1_grade4_new_candidate_'
            f'k{k}_{branch}_{start}_{stop}_selected_v1')


def grade3_126_lane():
    for start, stop in K3_126:
        stem = grade3_stem(3, '126', start, stop)
        if not receipt(stem):
            run('direct_splitting_coupled_vector_320_t4_s1_grade3_new_candidate_group_v1.py',
                3, '126', start, stop)
        assert receipt(stem)
    print('SEALED grade3 k3 126', flush=True)


def grade4_selected_lane():
    for start, stop in K4_84N:
        stem = grade4_stem(4, '84n', start, stop)
        if not receipt(stem):
            run('direct_splitting_coupled_vector_320_t4_s1_grade4_new_candidate_selected_group_v1.py',
                4, '84n', start, stop)
        assert receipt(stem)
    print('SEALED selected grade4 k4 84n', flush=True)


def main():
    while any(alive(pid) for pid in ACTIVE_K4_RUNNERS):
        print('WAIT active k4 runners',
              [(pid, alive(pid)) for pid in ACTIVE_K4_RUNNERS], flush=True)
        time.sleep(60)
    for start, stop in K4_84N:
        stem = grade3_stem(4, '84n', start, stop)
        if not receipt(stem):
            run('direct_splitting_coupled_vector_320_t4_s1_grade3_new_candidate_group_v1.py',
                4, '84n', start, stop)
        assert receipt(stem)
    for k, branch, start, stop in ((3, '36', 0, 15),
                                    (4, 'vector_scalar', 0, 1),
                                    (4, 'vector_scalar', 1, 2)):
        assert receipt(grade3_stem(k, branch, start, stop))
    for start, stop in ((0, 1), (1, 2)):
        assert receipt(grade4_stem(4, 'vector_scalar', start, stop))
    with ThreadPoolExecutor(max_workers=2) as pool:
        a = pool.submit(grade3_126_lane)
        b = pool.submit(grade4_selected_lane)
        a.result()
        b.result()
    run('direct_splitting_coupled_vector_320_t4_s1_grade3_new_candidate_full_reduce_v1.py')
    run('direct_splitting_coupled_vector_320_t4_s1_grade4_new_candidate_selected_reduce_v1.py')
    for pid in HELD_K5_RUNNERS:
        if alive(pid):
            os.kill(pid, signal.SIGCONT)
            print('RESUMED k5 runner', pid, flush=True)
    for stem in ('coupled_vector_320_t4_s1_grade3_new_candidate_full_reduce_v1',
                 'coupled_vector_320_t4_s1_grade4_new_candidate_selected_reduce_v1'):
        report = json.loads((BASE/f'{stem}.json').read_text())
        print('RESULT', stem, report['passed'], flush=True)
    print('DONE', flush=True)


if __name__ == '__main__':
    main()
