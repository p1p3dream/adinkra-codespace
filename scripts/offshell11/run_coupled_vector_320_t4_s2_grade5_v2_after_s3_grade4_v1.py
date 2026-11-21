#!/usr/bin/env python3
"""Run the normalized s2 grade-five replay after the active s3 replay exits."""

import json
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
S3_PID = 2423720
S3_RECEIPT = BASE / 'coupled_vector_320_t4_s3_grade4_full_selected_joint_v1.json'
S2_RECEIPT = BASE / 'coupled_vector_320_t4_s2_grade5_full_target_v2.json'
S2_SCRIPT = Path(__file__).with_name(
    'direct_splitting_coupled_vector_320_t4_s2_grade5_full_target_v2.py')


def alive(pid):
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    stat = Path(f'/proc/{pid}/stat')
    return stat.exists() and stat.read_text().split(') ', 1)[1][0] != 'Z'


def main():
    deadline = time.monotonic() + 48 * 3600
    while alive(S3_PID):
        assert time.monotonic() < deadline, 's3 replay exceeded wait deadline'
        time.sleep(60)
    if S3_RECEIPT.exists():
        s3 = json.loads(S3_RECEIPT.read_text())
        print('S3 RESULT', s3['passed'], s3['exact_zero'],
              s3['nonzero_keys'], flush=True)
    else:
        print('S3 exited without receipt; s2 replay is independent', flush=True)
    assert S2_SCRIPT.exists() and not S2_RECEIPT.exists()
    print('START NORMALIZED S2 GRADE FIVE FULL TARGET', flush=True)
    subprocess.run([sys.executable, '-u', str(S2_SCRIPT)], cwd=ROOT, check=True)
    s2 = json.loads(S2_RECEIPT.read_text())
    assert s2['passed']
    print('S2 RESULT', s2['selected_exact_zero'], s2['exact_zero'],
          s2['nonzero_keys'], flush=True)


if __name__ == '__main__':
    main()
