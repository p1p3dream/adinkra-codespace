#!/usr/bin/env python3
"""Fill missing k0/k1 old four-form theta8 highest blocks for the new defect."""

import argparse
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta8_highest as old

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
EXPECTED = {0: {'36': 0, '84': 1, '126': 1},
            1: {'36': 3, '84': 4, '126': 4}}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('k', type=int, choices=(0, 1))
    parser.add_argument('label', choices=('36', '84', '126'))
    args = parser.parse_args()
    expected = EXPECTED[args.k][args.label]
    out = BASE / f'coupled_third_old_theta8_highest_k{args.k}_{args.label}_v1.json'
    assert not out.exists()
    old.EXPECTED[args.k] = EXPECTED[args.k]
    solved = old.solve(args.k, args.label)
    assert solved['passed'] and solved['multiplicity'] == expected
    solved['schema'] = 'direct-splitting-coupled-third-old-theta8-highest-v1'
    solved['bindings'] = {str(p.relative_to(ROOT)): sha(p)
                          for p in (Path(old.__file__), Path(__file__),
                                    BASE/'theta8_preflight.json')}
    solved['boundary'] = ('Exact abstract highest basis for the previously '
                          'unneeded k0/k1 old four-form theta8 block. '
                          'Physical transport and new third-order image '
                          'are separate.')
    out.write_text(json.dumps(solved, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(out.relative_to(ROOT)), 'sha256': sha(out),
                      'weight_columns': solved['weight_columns'],
                      'raising_rows': solved['raising_rows'],
                      'multiplicity': solved['multiplicity'],
                      'supports': [len(x) for x in solved['basis']]}))


if __name__ == '__main__':
    main()
