#!/usr/bin/env python3
"""Image precomputed old-126 k5 copies ahead of the main sweep."""

import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_coupled_vector_320_t4_s1_k5_old_high_images_v1 import validate

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
IMAGE = ROOT/'scripts/offshell11/direct_splitting_coupled_vector_320_t4_s1_k5_old_targeted4_image_v1.py'


def main():
    for copy in range(6, 14):
        first = copy - copy % 2
        transport = BASE/f'coupled_vector_320_t4_s1_old_transport_k5_126_{first}_{first+2}_v1.json'
        for _ in range(360):
            if transport.exists():
                break
            time.sleep(15)
        else:
            raise TimeoutError(transport)
        assert copy in validate(transport)['copies']
        out = BASE/f'coupled_vector_320_t4_s1_k5_old_126_copy{copy}_targeted4_v1.json'
        if not out.exists():
            print('RUN 126', copy, flush=True)
            subprocess.run([sys.executable, str(IMAGE), str(transport), '126', str(copy)],
                           cwd=ROOT, check=True)
        assert validate(out)['copy'] == copy
        print('SEALED early 126', copy, flush=True)
    print('SEALED all early 126 k5 targeted columns', flush=True)


if __name__ == '__main__':
    main()
