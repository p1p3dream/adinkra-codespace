#!/usr/bin/env python3
"""Sequentially evaluate old k5 images on the s3 prior guard sample."""

import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
PRODUCER = Path(__file__).with_name(
    'direct_splitting_coupled_vector_320_t4_s3_prior_guard96_old_k5_group_v1.py')


def main():
    counts = {}
    for branch, expected in (('36', 24), ('126', 38)):
        seen = set()
        pattern = f'coupled_vector_320_t4_s1_old_transport_k5_{branch}_*_v1.json'
        paths = sorted(BASE.glob(pattern))
        assert paths
        for path in paths:
            receipt = json.loads(path.read_text())
            assert receipt['passed'] and receipt['external_type'] == branch
            start, stop = receipt['copies'][0], receipt['copies'][-1] + 1
            assert receipt['copies'] == list(range(start, stop))
            assert not seen.intersection(receipt['copies'])
            seen.update(receipt['copies'])
            output = BASE / (f'coupled_vector_320_t4_s3_prior_guard96_old_k5_'
                             f'{branch}_{start}_{stop}_v1.json')
            if output.exists():
                result = json.loads(output.read_text())
                assert result['passed'] and result['copies'] == receipt['copies']
                print('SKIP', branch, start, stop, flush=True)
            else:
                print('RUN', branch, start, stop, flush=True)
                subprocess.run([sys.executable, '-u', str(PRODUCER), branch,
                                str(start), str(stop)], cwd=ROOT, check=True)
        assert seen == set(range(expected))
        counts[branch] = len(paths)
    print('COMPLETE', counts, flush=True)


if __name__ == '__main__':
    main()
