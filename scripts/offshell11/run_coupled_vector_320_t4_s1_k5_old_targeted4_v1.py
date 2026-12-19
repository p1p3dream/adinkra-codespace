#!/usr/bin/env python3
"""Resume exact old k5 transports and residual-row images for every source copy."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
TRANSPORT = ROOT/'scripts/offshell11/direct_splitting_coupled_vector_320_t4_s1_k5_old_transport_v1.py'
IMAGE = ROOT/'scripts/offshell11/direct_splitting_coupled_vector_320_t4_s1_k5_old_targeted4_image_v1.py'


def run(*args):
    print('RUN', ' '.join(map(str, args)), flush=True)
    subprocess.run([sys.executable, *map(str, args)], cwd=ROOT, check=True)


def receipt(path):
    data = json.loads(path.read_text())
    assert data['passed'], path
    payload = ROOT/data['payload']
    assert payload.exists() and hashlib.sha256(payload.read_bytes()).hexdigest() == data['payload_sha256'], path
    return data


def main():
    for label, total, chunk in (('36', 24, 4), ('84', 34, 2), ('126', 38, 2)):
        coverage = {}
        for path in sorted(BASE.glob(f'coupled_vector_320_t4_s1_old_transport_k5_{label}_*_v1.json')):
            data = receipt(path)
            assert data['external_type'] == label
            for copy in data['copies']:
                assert copy not in coverage, (label, copy)
                coverage[copy] = path
        for copy in range(total):
            if copy not in coverage:
                first = copy - copy % chunk
                stop = min(total, first+chunk)
                precomputed = BASE/f'coupled_vector_320_t4_s1_old_transport_k5_{label}_{first}_{stop}_v1.json'
                if precomputed.exists():
                    data = receipt(precomputed)
                    assert data['copies'] == list(range(first, stop))
                    for j in data['copies']:
                        assert j not in coverage or coverage[j] == precomputed
                        coverage[j] = precomputed
            if copy not in coverage:
                block = [j for j in range(copy, min(total, copy+chunk))
                         if j not in coverage]
                assert block == list(range(block[0], block[-1]+1))
                first, stop = block[0], block[-1]+1
                run(TRANSPORT, label, '--start', first, '--stop', stop)
                transport_path = BASE/f'coupled_vector_320_t4_s1_old_transport_k5_{label}_{first}_{stop}_v1.json'
                assert receipt(transport_path)['copies'] == block
                for j in block:
                    coverage[j] = transport_path
            branches = ('84p', '84n') if label == '84' else (label,)
            for branch in branches:
                path = BASE/f'coupled_vector_320_t4_s1_k5_old_{branch}_copy{copy}_targeted4_v1.json'
                if path.exists():
                    assert receipt(path)['copy'] == copy
                    continue
                run(IMAGE, coverage[copy], branch, copy)
                data = receipt(path)
                assert data['branch'] == branch and data['copy'] == copy
            print('SEALED', label, copy, flush=True)
        assert set(coverage) == set(range(total))
    print('SEALED all 130 old k5 grade-four targeted columns', flush=True)


if __name__ == '__main__':
    main()
