#!/usr/bin/env python3
"""Exact nine-sector Spin9 N2 total768 ambient correction character."""
import hashlib
import itertools
import json
from collections import Counter
from pathlib import Path

import p06_grade18_h3_type768_character as spin

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'docs/11d-offshell-work/P06/actual-image-selector-n2-ambient-total768-independent-character.json'

def main():
    vector=Counter(spin.VECTOR);spinor=Counter(spin.SPINOR)
    metric=Counter(spin.add(spin.VECTOR[i],spin.VECTOR[j])
                   for i,j in itertools.combinations_with_replacement(range(9),2))
    metric[(0,0,0,0)]-=1
    three=spin.exterior(spin.VECTOR,3)
    gravitino=spin.tensor(vector,spinor);gravitino.subtract(spinor)
    fields={'44':metric,'84':three,'128':gravitino}
    radical=spin.exterior(spin.SPINOR,2)
    target=(3,3,3,1)
    matrix={left:{right:spin.multiplicity(spin.tensor(spin.tensor(a,radical),b),target)
                  for right,b in fields.items()}
            for left,a in fields.items()}
    assert matrix=={'44':{'44':0,'84':0,'128':9},
                    '84':{'44':0,'84':0,'128':23},
                    '128':{'44':9,'84':23,'128':0}}
    receipt={'schema':'p06-selector-n2-ambient-total768-independent-character-v1',
             'passed':True,'target_doubled_highest':list(target),
             'radical_degree':2,'radical_representation_dimension':120,
             'multiplicity_by_left_right':matrix,'total_multiplicity':64,
             'scope':'Complete generic-null ambient N2 type768 character in physical256_left tensor Lambda2(radical16) tensor physical256_right^*. No C_sigma, null-DVR liftability, Fhat or selector inference.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(hashlib.sha256(OUT.read_bytes()).hexdigest(),matrix)

if __name__=='__main__':main()
