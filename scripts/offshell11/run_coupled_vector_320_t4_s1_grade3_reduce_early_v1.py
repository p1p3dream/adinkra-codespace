#!/usr/bin/env python3
"""Reduce full grade three as soon as its last source group is sealed."""

import json
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
SUPERVISOR = 2049292
LAST = BASE/'coupled_vector_320_t4_s1_grade3_new_candidate_k3_126_20_23_full_v1.json'
OUT = BASE/'coupled_vector_320_t4_s1_grade3_new_candidate_full_reduce_v1.json'


def alive(pid):
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    stat = Path(f'/proc/{pid}/stat')
    return stat.exists() and stat.read_text().split(') ', 1)[1][0] != 'Z'


def main():
    deadline = time.monotonic()+6*3600
    while not LAST.exists():
        assert time.monotonic() < deadline and alive(SUPERVISOR)
        print('WAIT last grade-three source group', flush=True)
        time.sleep(60)
    assert json.loads(LAST.read_text())['passed']
    script = Path(__file__).resolve().parent/'direct_splitting_coupled_vector_320_t4_s1_grade3_new_candidate_full_reduce_v1.py'
    subprocess.run([sys.executable, '-u', str(script)], cwd=ROOT, check=True)
    result = json.loads(OUT.read_text())
    print('RESULT full grade three', result['passed'],
          result['nonzero_full_grade3_residual_keys'], flush=True)


if __name__ == '__main__':
    main()
