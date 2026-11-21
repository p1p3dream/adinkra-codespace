#!/usr/bin/env python3
"""Exact grade18 h3/N3 ambient type768 character and raw-weight size."""
import hashlib
import itertools
import json
from collections import Counter
from pathlib import Path

import p06_grade18_h3_type768_character as spin

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'docs/11d-offshell-work/P06/actual-image-selector-n3-ambient-total768-independent-character.json'

def main():
    V=Counter(spin.VECTOR);S=Counter(spin.SPINOR)
    metric=Counter(spin.add(spin.VECTOR[i],spin.VECTOR[j])
                   for i,j in itertools.combinations_with_replacement(range(9),2))
    metric[(0,0,0,0)]-=1
    three=spin.exterior(spin.VECTOR,3)
    gravitino=spin.tensor(V,S);gravitino.subtract(S)
    rawmetric=Counter(spin.add(spin.VECTOR[i],spin.VECTOR[j])
                      for i,j in itertools.combinations_with_replacement(range(9),2))
    rawgravitino=spin.tensor(V,S)
    physical={'44':metric,'84':three,'128':gravitino}
    raw={'44':rawmetric,'84':three,'128':rawgravitino}
    radical=spin.exterior(spin.SPINOR,3);target=(3,3,3,1)
    sectors=[('44','44'),('44','84'),('84','44'),('84','84'),('128','128')]
    entries=[]
    for left,right in sectors:
        m=spin.multiplicity(spin.tensor(spin.tensor(physical[left],radical),physical[right]),target)
        raw_count=spin.tensor(spin.tensor(raw[left],radical),raw[right])[target]
        entries.append({'sector':f'{left}x{right}','type768_multiplicity':m,
                        'raw_target_weight_columns':raw_count})
    assert [e['type768_multiplicity'] for e in entries]==[6,15,15,34,70]
    assert [e['raw_target_weight_columns'] for e in entries]==[1197,2447,2447,4791,13602]
    receipt={'schema':'p06-selector-n3-ambient-total768-independent-character-v1',
             'passed':True,'radical_degree':3,'radical_representation_dimension':560,
             'target_doubled_highest':list(target),'entries':entries,
             'total_type768_multiplicity':sum(e['type768_multiplicity'] for e in entries),
             'total_raw_target_weight_columns':sum(e['raw_target_weight_columns'] for e in entries),
             'scope':'Complete parity-allowed generic-null N3 ambient type768 character and raw target-weight column count for the grade18 h4 preimage. No C_sigma, Fhat or selector inference.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(hashlib.sha256(OUT.read_bytes()).hexdigest(),receipt['total_type768_multiplicity'],receipt['total_raw_target_weight_columns'])

if __name__=='__main__':main()
