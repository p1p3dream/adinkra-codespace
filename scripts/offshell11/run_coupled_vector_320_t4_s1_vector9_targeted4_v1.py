#!/usr/bin/env python3
"""Resume all k4 or k5 vector-parent vector9 residual-row images."""

import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
IMAGE = ROOT/'scripts/offshell11/direct_splitting_coupled_vector_320_t4_s1_vector9_targeted4_v1.py'


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('k', type=int, choices=(4, 5))
    args = parser.parse_args()
    count = 10 if args.k == 4 else 13
    for copy in range(count):
        path = BASE/f'coupled_vector_320_t4_s1_vector9_k{args.k}_copy{copy}_targeted4_v1.json'
        if not path.exists():
            subprocess.run([sys.executable, str(IMAGE), str(args.k), str(copy)],
                           cwd=ROOT, check=True)
        report = json.loads(path.read_text())
        assert report['passed'] and report['copy'] == copy
        payload = ROOT/report['payload']
        assert hashlib.sha256(payload.read_bytes()).hexdigest() == report['payload_sha256']
        print('SEALED', args.k, copy, report['nonzero_targeted_grade4_image_keys'], flush=True)
    print('SEALED all', count, 'vector9 grade-four targeted columns at k', args.k, flush=True)


if __name__ == '__main__':
    main()
