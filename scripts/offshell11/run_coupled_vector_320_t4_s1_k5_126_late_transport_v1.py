#!/usr/bin/env python3
"""Precompute disjoint old-126 k5 transport groups ahead of the main sweep."""

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
TRANSPORT = ROOT/'scripts/offshell11/direct_splitting_coupled_vector_320_t4_s1_k5_old_transport_v1.py'


def main():
    for start in range(14, 38, 2):
        out = BASE/f'coupled_vector_320_t4_s1_old_transport_k5_126_{start}_{start+2}_v1.json'
        if not out.exists():
            print('RUN 126 transport', start, start+2, flush=True)
            subprocess.run([sys.executable, str(TRANSPORT), '126', '--start', str(start),
                            '--stop', str(start+2)], cwd=ROOT, check=True)
        assert out.exists()
        print('SEALED 126 transport', start, start+2, flush=True)
    print('SEALED all late 126 k5 transports', flush=True)


if __name__ == '__main__':
    main()
