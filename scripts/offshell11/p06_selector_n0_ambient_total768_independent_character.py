#!/usr/bin/env python3
"""Complete generic-null h0 ambient type768 character for grade20 follow-up."""
import hashlib
import itertools
import json
import math
from collections import Counter
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'scripts/offshell11'))
import p06_grade18_h3_type768_character as weights

P06=ROOT/'docs/11d-offshell-work/P06'
OUT=P06/'actual-image-selector-n0-ambient-total768-independent-character.json'
TARGET=(3,3,3,1);RHO=(7,5,3,1)

def multiplicity(char):
    shifted=tuple(TARGET[i]+RHO[i] for i in range(4));total=0
    for perm in itertools.permutations(range(4)):
        inversion=sum(perm[i]>perm[j] for i in range(4) for j in range(i+1,4))
        for signs in itertools.product((-1,1),repeat=4):
            image=tuple(signs[i]*RHO[perm[i]] for i in range(4))
            key=tuple(shifted[i]-image[i] for i in range(4))
            total+=(-1 if inversion&1 else 1)*math.prod(signs)*char.get(key,0)
    return total

def main():
    V=Counter(weights.VECTOR);S=Counter(weights.SPINOR)
    F44=Counter(weights.add(weights.VECTOR[i],weights.VECTOR[j])
                for i,j in itertools.combinations_with_replacement(range(9),2));F44[(0,0,0,0)]-=1
    F84=weights.exterior(weights.VECTOR,3)
    F128=weights.tensor(V,S);F128.subtract(S)
    fields={'44':F44,'84':F84,'128':F128}
    matrix={a:{b:multiplicity(weights.tensor(A,B)) for b,B in fields.items()}
            for a,A in fields.items()}
    assert matrix=={'44':{'44':0,'84':0,'128':0},
                    '84':{'44':0,'84':0,'128':1},
                    '128':{'44':0,'84':1,'128':0}}
    result={'schema':'p06-selector-n0-ambient-total768-independent-character-v1',
            'passed':True,'height':0,'radical_degree':0,
            'target_doubled_highest':list(TARGET),
            'multiplicity_by_left_right':matrix,'total_multiplicity':2,
            'scope':'Complete Spin9 type768 character of the h0/N0 generic-null ambient triple-Morita source physical256_left tensor physical256_right^*. Exactly one 84×128 and one 128×84 copy. No Fhat, C_sigma or selector inference.'}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(hashlib.sha256(OUT.read_bytes()).hexdigest(),matrix)

if __name__=='__main__':main()
