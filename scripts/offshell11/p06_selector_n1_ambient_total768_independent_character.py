#!/usr/bin/env python3
"""Complete generic-null triple-Morita h1 ambient type768 character inventory."""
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
OUT=P06/'actual-image-selector-n1-ambient-total768-independent-character.json'
BRIDGE=ROOT/'docs/constrained-construction-physical-socle-actual-two-constraint-bridge-20260913.md'
TARGET=(3,3,3,1);RHO=(7,5,3,1)

def mult(char):
    shifted=tuple(TARGET[i]+RHO[i] for i in range(4))
    result=0
    for perm in itertools.permutations(range(4)):
        inv=sum(perm[i]>perm[j] for i in range(4) for j in range(i+1,4))
        for signs in itertools.product((-1,1),repeat=4):
            image=tuple(signs[i]*RHO[perm[i]] for i in range(4))
            key=tuple(shifted[i]-image[i] for i in range(4))
            result+=(-1 if inv&1 else 1)*math.prod(signs)*char.get(key,0)
    return result

def main():
    V=Counter(weights.VECTOR);S=Counter(weights.SPINOR)
    F44=Counter(weights.add(weights.VECTOR[i],weights.VECTOR[j])
                for i,j in itertools.combinations_with_replacement(range(9),2))
    F44[(0,0,0,0)]-=1
    F84=weights.exterior(weights.VECTOR,3)
    F128=weights.tensor(V,S);F128.subtract(S)
    fields={'44':F44,'84':F84,'128':F128}
    assert {name:sum(c.values()) for name,c in fields.items()}=={'44':44,'84':84,'128':128}
    matrix={}
    for left,a in fields.items():
        matrix[left]={}
        for right,b in fields.items():
            matrix[left][right]=mult(weights.tensor(weights.tensor(a,S),b))
    assert matrix=={'44':{'44':0,'84':2,'128':0},
                    '84':{'44':2,'84':6,'128':0},
                    '128':{'44':0,'84':0,'128':10}}
    assert sum(sum(row.values()) for row in matrix.values())==20
    assert 'S_D tensor S_rad tensor S_rad*' in BRIDGE.read_text()
    receipt={'schema':'p06-selector-n1-ambient-total768-independent-character-v1',
             'passed':True,'target_doubled_highest':list(TARGET),
             'radical_degree':1,'right_factor':'dual physical 44+84|128 under the archived invariant pairing',
             'multiplicity_by_left_right':matrix,'total_multiplicity':20,
             'bridge_sha256':hashlib.sha256(BRIDGE.read_bytes()).hexdigest(),
             'scope':'Complete abstract Spin9 type768 multiplicity in the generic-null h1 ambient triple-Morita factor (44+84|128)_left tensor radical16 tensor (44+84|128)_right. No C_sigma restriction or O-integral liftability is needed for this ambient upper bound; Fhat and selector are separate.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(hashlib.sha256(OUT.read_bytes()).hexdigest(),matrix)

if __name__=='__main__':main()
