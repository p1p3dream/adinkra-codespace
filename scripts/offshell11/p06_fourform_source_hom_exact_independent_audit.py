#!/usr/bin/env python3
"""Independent Weyl-alternant overlap audit of finite four-form source Hom inventory."""
import hashlib
import json
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations, product
from pathlib import Path

from p06_curvature_fourform_grade26_hom_independent import fixture

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
TARGET=P06/'actual-image-curvature-fourform-source-hom-exact-inventory.json'
OUT=P06/'actual-image-curvature-fourform-source-hom-exact-independent-audit.json'
ZERO=(0,)*5
V=[ZERO]+[tuple(sign*(i==j) for i in range(5)) for j in range(5) for sign in (-1,1)]

def add(a,b):return tuple(x+y for x,y in zip(a,b))
def symmetric(m):
    if m<0:return Counter()
    out=Counter()
    for choice in combinations_with_replacement(range(11),m):
        weight=ZERO
        for index in choice:weight=add(weight,V[index])
        out[weight]+=1
    return out
def tensor(a,b):
    out=Counter()
    for x,m in a.items():
        for y,n in b.items():out[add(x,y)]+=m*n
    return +out
def highest(label):
    a=list(map(int,label))
    return tuple(sum(a[j] for j in range(i,4))+a[4]//2 for i in range(5)) if a[4]%2==0 else None

def rho_shifts():
    rho=(9,7,5,3,1)
    shifts=Counter()
    for perm in permutations(range(5)):
        parity=sum(perm[i]>perm[j] for i in range(5) for j in range(i+1,5))
        for signs in product((-1,1),repeat=5):
            delta=tuple((rho[i]-signs[i]*rho[perm[i]])//2 for i in range(5))
            s=(-1 if parity&1 else 1)
            for z in signs:s*=z
            shifts[delta]+=s
    return +shifts if all(z>=0 for z in shifts.values()) else {k:v for k,v in shifts.items() if v}

def main():
    saved=json.loads(TARGET.read_text());assert saved['passed']
    form=Counter()
    for indices in combinations(range(11),4):
        weight=ZERO
        for index in indices:weight=add(weight,V[index])
        form[weight]+=1
    assert sum(form.values())==330
    levels={n:fixture(max(n,32-n)) for n in range(33)}
    unique=sorted({label for data in levels.values() for label in data})
    shifts=rho_shifts()
    assert sum(abs(x) for x in shifts.values())==3840
    weights={label:highest(label) for label in unique}
    counts=[]
    m9_nonzero={}
    for m in range(10):
        harmonic=symmetric(m)
        for weight,value in symmetric(m-2).items():harmonic[weight]-=value
        harmonic=+harmonic
        source=tensor(harmonic,form)
        multiplicities={}
        for label,lam in weights.items():
            if lam is None:continue
            count=sum(sign*source.get(add(lam,shift),0) for shift,sign in shifts.items())
            assert count>=0
            if count:multiplicities[label]=count
        per_level={n:sum(multiplicities.get(label,0)*copies
                         for label,copies in data.items()) for n,data in levels.items()}
        count=sum(per_level.values())
        assert count==saved['rows'][m]['generator_count']
        assert {str(n):v for n,v in per_level.items() if v}==saved['rows'][m]['target_level_counts']
        counts.append(count)
        if m==9:m9_nonzero=multiplicities
    assert counts==[18,22,70,58,72,38,22,7,3,0]
    assert sum(counts)==310 and not m9_nonzero
    receipt={'schema':'p06-fourform-source-hom-exact-independent-audit-v1',
             'passed':True,'method':'Independent multiset vector-weight symmetric characters, exterior-four weight combinations, B5 Weyl alternant multiplicity at each saved exterior-spinor irrep; no producer tensor decomposition used.',
             'primitive_counts':counts,'free_C_s_rank':sum(counts),
             'm9_target_overlap':0,'max_primitive_degree':8,
             'scope':'Exact source-Hom character audit only. It does not establish constrained source membership, relation descent, selector regularity, or a universal off-shell theorem.',
             'input_sha256':{str(TARGET.relative_to(ROOT)):hashlib.sha256(TARGET.read_bytes()).hexdigest()}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(OUT,hashlib.sha256(OUT.read_bytes()).hexdigest())
if __name__=='__main__':main()
