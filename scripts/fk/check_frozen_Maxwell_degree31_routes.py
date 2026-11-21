#!/usr/bin/env python3
"""Independent antisymmetrized left Clifford replay for complete route slices."""

import argparse
from collections import Counter,defaultdict
from hashlib import sha256
from itertools import combinations,permutations
import json
from math import factorial
from pathlib import Path

import numpy as np

from evaluate_frozen_Maxwell_top_metric import MASK_INDEX


def direct_left(d,word,B):
    # Upper/first-lower grades represented using ascending Weyl words.
    b=1<<d
    if not word&b:
        yield word|b,(-1)**((word&(b-1)).bit_count())
    for j,c in B[d]:
        b=1<<j
        if word&b:
            yield word^b,c*(-1)**((word&(b-1)).bit_count())


def antisym(d,word,B,targets=MASK_INDEX):
    out=defaultdict(complex)
    for seq in permutations(d):
        sign=(-1)**sum(a>b for j,a in enumerate(seq) for b in seq[j+1:])
        M={word:sign}
        for a in reversed(seq):
            N=defaultdict(complex)
            for x,v in M.items():
                for y,c in direct_left(a,x,B):
                    N[y]+=c*v
            M=N
        for m,c in M.items():
            out[m]+=c
    den=factorial(len(d))
    res={}
    for j,z in out.items():
        if z and j in targets:
            assert int(z.real)%den==0 and int(z.imag)%den==0
            res[targets[j]]=complex(int(z.real)//den,int(z.imag)//den)
    return res


def run(stage,out):
    path=stage/'stage.npz'
    Z=np.load(path)
    keys=Z['source_keys']
    R=Z['routes']; O=Z['offsets']
    B=[]
    for row in Z['B']:
        B.append([(i,complex(*map(int,q))) for i,q in enumerate(row) if q.any()])
    groups=defaultdict(list)
    for j,(m,h,s) in enumerate(keys):
        groups[(int(m).bit_count(),int(s))].append(j)
    selected={k for j in groups.values() for k in (j[0],j[len(j)//2],j[-1])}
    memo=defaultdict(lambda:defaultdict(complex))
    for d,(a,b) in enumerate(zip(O,O[1:])):
        for label,src,r,i in R[a:b]:
            if int(src) in selected:
                memo[int(src)][d,int(label)]+=complex(int(r),int(i))
    inspect=Counter()
    for k in sorted(selected):
        word,h,scale=map(int,keys[k])
        want={}
        for d in ((0,2) if scale else (1,3)):
            for i,w in enumerate(combinations(range(32),d)):
                op=(
                    h*4960+i if d==3 else 320*4960+h*32+i if d==1 else
                    320*(4960+32)+i if d==2 else 320*(4960+32)+496)
                for j,z in antisym(w,word,B).items():
                    want[j,op]=z
                inspect[str(word.bit_count())+':'+str(d)]+=1
        have={a:b for a,b in memo[k].items() if b}
        assert want==have,(k,word,h,scale,len(want),len(have))
    result=dict(schema='11d-frozen-Maxwell-degree31-independent-Weyl-route-v1',
         stage_sha256=sha256(path.read_bytes()).hexdigest(),full_source_coordinates_checked=len(selected),
         complete_coordinate_operator_words_checked=sum(inspect.values()),
         checked_words_by_source_grade_and_operator_degree=inspect,
         checked_mutations='Any additional, missing, or sign-altered entry on these complete source slices changes an exact comparison.')
    out.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(len(selected),sum(inspect.values()),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage',type=Path)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    run(a.stage,a.out)
