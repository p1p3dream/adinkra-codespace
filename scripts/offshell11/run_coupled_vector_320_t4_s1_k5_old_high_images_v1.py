#!/usr/bin/env python3
"""Image disjoint precomputed high old-84 k5 copies while the main sweep handles low copies."""

import hashlib
import json
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
IMAGE = ROOT/'scripts/offshell11/direct_splitting_coupled_vector_320_t4_s1_k5_old_targeted4_image_v1.py'


def validate(path):
    report = json.loads(path.read_text())
    assert report['passed']
    payload = ROOT/report['payload']
    assert hashlib.sha256(payload.read_bytes()).hexdigest() == report['payload_sha256']
    return report


def main():
    for copy in range(20, 34):
        first = copy - copy % 2
        transport = BASE/f'coupled_vector_320_t4_s1_old_transport_k5_84_{first}_{first+2}_v1.json'
        for _ in range(360):
            if transport.exists():
                break
            time.sleep(15)
        else:
            raise TimeoutError(transport)
        assert copy in validate(transport)['copies']
        for branch in ('84p', '84n'):
            out = BASE/f'coupled_vector_320_t4_s1_k5_old_{branch}_copy{copy}_targeted4_v1.json'
            if not out.exists():
                print('RUN', branch, copy, flush=True)
                subprocess.run([sys.executable, str(IMAGE), str(transport), branch, str(copy)],
                               cwd=ROOT, check=True)
            assert validate(out)['copy'] == copy
        print('SEALED high 84', copy, flush=True)
    print('SEALED all high 84 k5 targeted columns', flush=True)


if __name__ == '__main__':
    main()
