#!/usr/bin/env python3
"""Exact Spin9 invariant vector-parent theta10 channel inventory."""
import hashlib
import itertools
import json
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_higher_character as char

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
OLD = BASE/'theta10_full_character_independent_audit.json'
OUT = BASE/'coupled_vector_320_theta10_character_v1.json'

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    assert not OUT.exists()
    exterior = [Counter() for _ in range(11)]
    exterior[0][(0,0,0,0)] = 1
    for weight in itertools.product((-1,1),repeat=4):
        for degree in range(10,0,-1):
            for old,count in list(exterior[degree-1].items()):
                exterior[degree][tuple(old[i]+weight[i] for i in range(4))] += count
    rho,weyl = char.weyl_signed_rho()
    rows = []
    for k in range(11):
        weights = Counter()
        for left,n in exterior[k].items():
            for right,m in exterior[10-k].items():
                weights[tuple(left[i]+right[i] for i in range(4))] += n*m
        scalar = char.multiplicity(weights,rho,weyl,(0,0,0,0))
        vector9 = char.multiplicity(weights,rho,weyl,(2,0,0,0))
        rows.append({'radical_degree':k,'scalar_copies':scalar,
                     'vector9_copies':vector9,
                     'physical_channels':2*scalar+vector9})
    assert rows==list(reversed([dict(x,radical_degree=10-x['radical_degree']) for x in rows]))
    old = json.loads(OLD.read_text())
    assert old['passed'] and old['physical_source_total']==650
    total_vector = sum(x['physical_channels'] for x in rows)
    report = {'schema':'coupled-vector-320-theta10-character-v1',
              'passed':True,'theta10_vector_by_radical_degree':rows,
              'vector_physical_invariant_channels':total_vector,
              'old_fourform_physical_invariant_channels':650,
              'combined_physical_invariant_channels':650+total_vector,
              'bindings':{str(p.relative_to(ROOT)):sha(p)
                          for p in (OLD,Path(char.__file__),Path(__file__))},
              'boundary':'Spin9 character capacity only for a prospective fourth-momentum-order correction. Split transverse momentum breaks Spin9, so this is not a complete mixed-row count, projected-image rank, fourth-order solve, source typing or physical quotient.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'vector_channels':total_vector,
                      'combined_channels':650+total_vector,'rows':rows}))

if __name__=='__main__':
    main()
