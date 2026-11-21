#!/usr/bin/env python3
"""Exact Spin9 invariant count of the projected theta7 W320 target."""
import hashlib
import itertools
import json
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_higher_character as char

OUT = ROOT/'results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_theta7_target_character_v1.json'

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    assert not OUT.exists()
    weights = list(itertools.product((-1, 1), repeat=4))
    exterior = [Counter() for _ in range(8)]
    exterior[0][(0, 0, 0, 0)] = 1
    for weight in weights:
        for degree in range(7, 0, -1):
            for old, count in list(exterior[degree-1].items()):
                exterior[degree][tuple(old[i]+weight[i] for i in range(4))] += count
    rho, weyl = char.weyl_signed_rho()
    rows = []
    for k in range(8):
        character = Counter()
        for radical, count in exterior[k].items():
            for active, multiplicity in exterior[7-k].items():
                character[tuple(radical[i]+active[i] for i in range(4))] += count*multiplicity
        spinor16 = char.multiplicity(character, rho, weyl, (1, 1, 1, 1))
        vector_spinor128 = char.multiplicity(character, rho, weyl, (3, 1, 1, 1))
        rows.append({'radical_degree': k, 'spinor16': spinor16,
                     'vector_spinor128': vector_spinor128,
                     'W320_singlets': 4*spinor16+2*vector_spinor128})
    assert [x['W320_singlets'] for x in rows] == [6, 18, 40, 66, 66, 40, 18, 6]
    report = {'schema': 'coupled-vector-320-theta7-target-character-v1',
              'passed': True, 'theta7_by_radical_degree': rows,
              'invariant_target_dimension': sum(x['W320_singlets'] for x in rows),
              'W320_spin9_decomposition': '4 copies of 16 plus 2 copies of 128',
              'weyl_group_order': len(weyl),
              'bindings': {str(p.relative_to(ROOT)): sha(p)
                           for p in (Path(char.__file__), Path(__file__))},
              'boundary': 'Character dimension only. A complete physical coordinate frame and residual replay are separate.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'dimension': report['invariant_target_dimension']}))

if __name__ == '__main__':
    main()
