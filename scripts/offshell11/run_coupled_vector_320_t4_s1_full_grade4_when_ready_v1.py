#!/usr/bin/env python3
"""Launch the full fourth-grade defect after the candidate's necessary gates."""

import json
import os
import signal
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
SUPERVISOR = 2049292
K5_RUNNERS = (2028553, 2033397, 2035807, 2036430, 2039387)
GRADE3 = BASE/'coupled_vector_320_t4_s1_grade3_new_candidate_full_reduce_v1.json'
GRADE4_SELECTED = BASE/'coupled_vector_320_t4_s1_grade4_new_candidate_selected_reduce_v1.json'
FULL_DEFECT = BASE/'coupled_vector_320_t4_s1_grade4_full_defect_v1.json'


def alive(pid):
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    stat = Path(f'/proc/{pid}/stat')
    return stat.exists() and stat.read_text().split(') ', 1)[1][0] != 'Z'


def children(pid):
    path = Path(f'/proc/{pid}/task/{pid}/children')
    return [int(value) for value in path.read_text().split()] if path.exists() else []


def main():
    deadline = time.monotonic()+12*3600
    while alive(SUPERVISOR):
        assert time.monotonic() < deadline, 'candidate supervisor wait exceeded 12 hours'
        print('WAIT candidate supervisor', SUPERVISOR, flush=True)
        time.sleep(60)
    assert GRADE3.exists() and GRADE4_SELECTED.exists(), 'necessary guard receipts absent'
    grade3 = json.loads(GRADE3.read_text())
    grade4 = json.loads(GRADE4_SELECTED.read_text())
    print('GATES', grade3['passed'], grade4['passed'], flush=True)
    if not (grade3['passed'] and grade3['full_grade3_zero'] and
            grade4['passed'] and grade4['selected_grade4_zero']):
        print('SKIP full grade-four defect: necessary gate failed', flush=True)
        return
    if FULL_DEFECT.exists():
        assert json.loads(FULL_DEFECT.read_text())['passed']
        print('FULL grade-four defect already sealed', flush=True)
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
        script = Path(__file__).resolve().parent/'direct_splitting_coupled_vector_320_t4_s1_grade4_full_defect_v1.py'
        print('RUN full grade-four defect', flush=True)
        subprocess.run([sys.executable, '-u', str(script)], cwd=ROOT, check=True)
        assert FULL_DEFECT.exists() and json.loads(FULL_DEFECT.read_text())['passed']
        print('SEALED full grade-four defect', flush=True)
    finally:
        for pid in held:
            if alive(pid):
                os.kill(pid, signal.SIGCONT)
                print('RESUMED k5 runner', pid, flush=True)


if __name__ == '__main__':
    main()
