#!/usr/bin/env python3
"""Exact Spin9 vector-parent theta8 invariant channel inventory."""
import hashlib, itertools, json, sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_higher_character as char

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT = BASE/'coupled_vector_320_theta8_character_v1.json'

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    assert not OUT.exists()
    weights = list(itertools.product((-1,1), repeat=4))
    exterior = [Counter() for _ in range(9)]
    exterior[0][(0,0,0,0)] = 1
    for weight in weights:
        for degree in range(8,0,-1):
            for old, count in list(exterior[degree-1].items()):
                exterior[degree][tuple(old[i]+weight[i] for i in range(4))] += count
    rho, weyl = char.weyl_signed_rho()
    rows = []
    for k in range(9):
        weights_k = Counter()
        for left, n in exterior[k].items():
            for right, m in exterior[8-k].items():
                weights_k[tuple(left[i]+right[i] for i in range(4))] += n*m
        scalar = char.multiplicity(weights_k, rho, weyl, (0,0,0,0))
        vector9 = char.multiplicity(weights_k, rho, weyl, (2,0,0,0))
        rows.append({'radical_degree':k, 'scalar_copies':scalar,
                     'vector9_copies':vector9,
                     'physical_channels':2*scalar+vector9})
    assert [x['scalar_copies'] for x in rows] == list(reversed([x['scalar_copies'] for x in rows]))
    assert [x['vector9_copies'] for x in rows] == list(reversed([x['vector9_copies'] for x in rows]))
    result = {
        'schema':'direct-splitting-coupled-vector-320-theta8-character-v1',
        'passed':True, 'theta8_by_radical_degree':rows,
        'total_physical_invariant_channels':sum(x['physical_channels'] for x in rows),
        's2_possible_source_grades':{str(k):rows[k]['physical_channels'] for k in range(3,7)},
        'bindings':{str(p.relative_to(ROOT)):sha(p)
                    for p in (Path(char.__file__),Path(__file__))},
        'boundary':'Weyl-character inventory only. It does not construct highest bases, vector-parent projected images, a correction rank, or an s2 lift.'
    }
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'rows':rows,'total':result['total_physical_invariant_channels']}))

if __name__=='__main__':
    main()
