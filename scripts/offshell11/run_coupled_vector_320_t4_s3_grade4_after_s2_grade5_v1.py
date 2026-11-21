#!/usr/bin/env python3
"""Run the s3 full selected grade-four replay after the s2 job exits."""

import json
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
S2_PID = 2362779
S2_RECEIPT = BASE / 'coupled_vector_320_t4_s2_grade5_full_target_v1.json'
S3_CANARY = BASE / 'coupled_vector_320_t4_s3_joint200_direct_source_canary_v1.json'
S3_RECEIPT = BASE / 'coupled_vector_320_t4_s3_grade4_full_selected_joint_v1.json'
S3_SCRIPT = Path(__file__).with_name(
    'direct_splitting_coupled_vector_320_t4_s3_grade4_full_selected_joint_v1.py')


def alive(pid):
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    stat = Path(f'/proc/{pid}/stat')
    return stat.exists() and stat.read_text().split(') ', 1)[1][0] != 'Z'


def main():
    deadline = time.monotonic() + 24 * 3600
    while alive(S2_PID):
        assert time.monotonic() < deadline, 's2 grade-five job exceeded wait deadline'
        time.sleep(60)
    assert S2_RECEIPT.exists(), 's2 job exited without its receipt'
    s2 = json.loads(S2_RECEIPT.read_text())
    assert s2['passed'], 's2 receipt did not pass its execution checks'
    print('S2 RESULT', s2['exact_zero'], s2['nonzero_keys'], flush=True)
    canary = json.loads(S3_CANARY.read_text())
    assert canary['passed'] and canary['exact_zero'] and canary['target_keys'] == 200
    assert S3_SCRIPT.exists()
    assert not S3_RECEIPT.exists(), 's3 full selected receipt already exists'
    print('START S3 FULL SELECTED GRADE FOUR', flush=True)
    subprocess.run([sys.executable, '-u', str(S3_SCRIPT)], cwd=ROOT, check=True)
    s3 = json.loads(S3_RECEIPT.read_text())
    assert s3['passed']
    print('S3 RESULT', s3['exact_zero'], s3['nonzero_keys'], flush=True)


if __name__ == '__main__':
    main()
