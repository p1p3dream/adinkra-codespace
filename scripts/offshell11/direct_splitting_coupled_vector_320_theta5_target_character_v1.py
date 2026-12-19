#!/usr/bin/env python3
"""Exact Spin9 singlet count of the projected theta5 W320 target."""

import hashlib
import itertools
import json
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_higher_character as b4

OUT = ROOT / 'results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_theta5_target_character_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    weights = list(itertools.product((-1, 1), repeat=4))
    exterior = [Counter() for _ in range(6)]
    exterior[0][(0, 0, 0, 0)] = 1
    for weight in weights:
        for degree in range(5, 0, -1):
            for prior, count in list(exterior[degree-1].items()):
                exterior[degree][tuple(prior[i]+weight[i] for i in range(4))] += count
    rho, weyl = b4.weyl_signed_rho()
    rows = []
    for k in range(6):
        character = Counter()
        for left, n in exterior[k].items():
            for right, m in exterior[5-k].items():
                character[tuple(left[i]+right[i] for i in range(4))] += n*m
        n16 = b4.multiplicity(character, rho, weyl, (1, 1, 1, 1))
        n128 = b4.multiplicity(character, rho, weyl, (3, 1, 1, 1))
        rows.append({'radical_degree': k, 'spinor16': n16, 'vector_spinor128': n128,
                     'W320_singlets': 4*n16+2*n128})
    assert [row['W320_singlets'] for row in rows] == [2, 12, 30, 30, 12, 2]
    report = {
        'schema': 'direct-splitting-coupled-vector-320-theta5-target-character-v1',
        'passed': True,
        'W320_spin9_decomposition': '4 copies of 16 plus 2 copies of 128',
        'theta5_by_radical_degree': rows,
        'invariant_target_dimension': sum(row['W320_singlets'] for row in rows),
        'weyl_group_order': len(weyl),
        'bindings': {str(p.relative_to(ROOT)): sha(p)
                     for p in (Path(b4.__file__), Path(__file__))},
        'boundary': ('Exact representation dimension only. It does not '
                     'construct physical target Clebsch coefficients, '
                     'a source image, or a cokernel vector.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'dimension': report['invariant_target_dimension']}))


if __name__ == '__main__':
    main()
