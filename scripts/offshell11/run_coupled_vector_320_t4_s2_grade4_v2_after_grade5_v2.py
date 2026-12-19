#!/usr/bin/env python3
"""Run the normalized s2 grade-four replay after its grade-five replay exits."""

import json
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
GRADE5_WATCH_PID = 2424062
GRADE5 = BASE / 'coupled_vector_320_t4_s2_grade5_full_target_v2.json'
GRADE4 = BASE / 'coupled_vector_320_t4_s2_grade4_full_target_v2.json'
SCRIPT = Path(__file__).with_name(
    'direct_splitting_coupled_vector_320_t4_s2_grade4_full_target_v2.py')


def alive(pid):
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    stat = Path(f'/proc/{pid}/stat')
    return stat.exists() and stat.read_text().split(') ', 1)[1][0] != 'Z'


def main():
    deadline = time.monotonic() + 72 * 3600
    while alive(GRADE5_WATCH_PID):
        assert time.monotonic() < deadline, 'grade-five replay exceeded wait deadline'
        time.sleep(60)
    if GRADE5.exists():
        grade5 = json.loads(GRADE5.read_text())
        print('GRADE FIVE RESULT', grade5['passed'],
              grade5['selected_exact_zero'], grade5['exact_zero'], flush=True)
    else:
        print('GRADE FIVE exited without receipt; grade four is independent',
              flush=True)
    assert SCRIPT.exists() and not GRADE4.exists()
    print('START NORMALIZED S2 GRADE FOUR FULL TARGET', flush=True)
    subprocess.run([sys.executable, '-u', str(SCRIPT)], cwd=ROOT, check=True)
    grade4 = json.loads(GRADE4.read_text())
    assert grade4['passed']
    print('GRADE FOUR RESULT', grade4['selected_exact_zero'],
          grade4['exact_zero'], grade4['nonzero_keys'], flush=True)


if __name__ == '__main__':
    main()
