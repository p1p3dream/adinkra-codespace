#!/usr/bin/env python3
"""Independent B5 weight-character replay of new fermion Hom inventory."""
from collections import Counter
from itertools import combinations, permutations, product
from pathlib import Path
import hashlib
import json

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031'
TARGET=BASE/'new_fermion_rep_inventory.json'
OUT=BASE/'new_fermion_rep_independent_audit.json'
ZERO=(0,)*5
V=[ZERO]+[tuple(sign*(j==i) for j in range(5)) for i in range(5) for sign in (-1,1)]

def plus(a,b):return tuple(x+y for x,y in zip(a,b))
def conv(a,b):
    out=Counter()
    for x,m in a.items():
        for y,n in b.items():out[plus(x,y)]+=m*n
    return +out
def ext(k):
    out=Counter()
    for choice in combinations(range(11),k):
        weight=ZERO
        for i in choice:weight=plus(weight,V[i])
        out[weight]+=1
    return out

def inv(character):
    # Coefficient of e^rho in character times the B5 Weyl denominator.
    rho=(9,7,5,3,1)
    total=0
    for perm in permutations(range(5)):
        parity=sum(perm[i]>perm[j] for i in range(5) for j in range(i+1,5))
        for signs in product((-1,1),repeat=5):
            shifted=tuple((rho[i]-signs[i]*rho[perm[i]])//2 for i in range(5))
            total+=(-1 if parity&1 else 1)*int(__import__('math').prod(signs))*character.get(shifted,0)
    return total

def subtract(a,b):
    out=a.copy()
    for key,value in b.items():out[key]-=value
    assert all(value>=0 for value in out.values())
    return +out

def main():
    saved=json.loads(TARGET.read_text());assert saved['passed']
    exterior=[ext(k) for k in range(6)]
    ss=Counter()
    for left in product((-1,1),repeat=5):
        for right in product((-1,1),repeat=5):
            ss[tuple((a+b)//2 for a,b in zip(left,right))]+=1
    folded=Counter()
    for form in exterior:folded.update(form)
    assert ss==folded
    v=exterior[1]
    w32=ss
    w320=subtract(conv(v,ss),ss)
    w1408=subtract(conv(exterior[2],ss),conv(v,ss))
    assert [sum(x.values()) for x in (w32,w320,w1408)]==[1024,10240,45056]
    reps={'S32':w32,'gamma_traceless_vector_spinor320':w320,
          'gamma_traceless_twoform_spinor1408':w1408}
    hooks={}
    for k in range(1,4):
        hooks[f'hook{k}']=subtract(subtract(conv(v,exterior[k]),exterior[k-1]),exterior[k+1])
    bosons={'scalar1':exterior[0],'form11':exterior[1],
            'form55':exterior[2],'form165':exterior[3],**hooks}
    rows={}
    for name,boson in bosons.items():
        got={'constant_Hom':{},'momentum_linear_Hom':{},'dimension':sum(boson.values())}
        for label,char in reps.items():
            got['constant_Hom'][label]=inv(conv(boson,char))
            got['momentum_linear_Hom'][label]=inv(conv(conv(boson,char),v))
        rows[name]=got
    for row in saved['rows']:
        assert rows[row['target']]=={key:row[key] for key in ('constant_Hom','momentum_linear_Hom','dimension')}
    assert saved['candidate']['dimension']==320+1408==1728
    assert saved['candidate']['dimension_slack']==1728-1715==13
    receipt={'schema':'p04-new-fermion-representation-independent-audit-v1',
             'passed':True,'spinor_square_character_identity':True,
             'character_dimension_32_320_1408':[1024,10240,45056],
             'boson_dimensions':{k:v['dimension'] for k,v in rows.items()},
             'Hom_rows':rows,
             'template_scope':'320+1408 is a dimension-compatible representation template, not a proved minimal fermion extension or a complete Q/gauge architecture.',
             'input_sha256':{str(TARGET.relative_to(ROOT)):hashlib.sha256(TARGET.read_bytes()).hexdigest()}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(OUT,hashlib.sha256(OUT.read_bytes()).hexdigest())
if __name__=='__main__':main()
