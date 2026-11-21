#!/usr/bin/env python3
"""Complete the 40 old-84 k3 images on the grade-three residual probe."""

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
PROBE = ROOT/'scripts/offshell11/direct_splitting_coupled_vector_320_t4_s1_grade3_old_k3_probe_v1.py'


def main():
    for start in (0, 5, 10, 15):
        stop = start+5
        receipt = BASE/f'coupled_vector_320_t4_s0_old_transport_k3_84_{start}_{stop}_v1.json'
        out = BASE/f'coupled_vector_320_t4_s1_grade3_old_k3_84_{start}_{stop}_probe_v1.json'
        assert receipt.exists()
        if not out.exists():
            print('RUN old k3 84', start, stop, flush=True)
            subprocess.run([sys.executable, str(PROBE), str(receipt)], cwd=ROOT, check=True)
        assert out.exists()
        print('SEALED old k3 84', start, stop, flush=True)
    print('SEALED all 40 old k3 84 grade-three probe images', flush=True)


if __name__ == '__main__':
    main()
