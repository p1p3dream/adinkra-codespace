#!/usr/bin/env python3
"""Abstract field-side 20100 projection canary for q3 longitudinal120."""

import hashlib
import itertools
import json
import math
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'docs/11d-offshell-work/P06'
RELATION=BASE/'actual-image-curvature-fourform-grade20-q3-relation-rank.json'
PATHS=BASE/'actual-image-curvature-fourform-grade20-q3-20100-pbw-path-basis.json'
SOURCE=BASE/'actual-image-curvature-fourform-grade20-q3-20100-longitudinal.json'
OUT=BASE/'actual-image-curvature-fourform-grade20-q3-20100-abstract-clebsch.json'
V=(1,2,3,4,5,0,-5,-4,-3,-2,-1)

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def step(state,root,raising=False):
    out=defaultdict(int);k=root+1
    for (sym,wedge),coefficient in state.items():
        for slot,index in enumerate(sym):
            value=V[index];moved=None
            if root<4:
                if raising:
                    if value==k+1:moved=(k,1)
                    elif value==-k:moved=(-(k+1),-1)
                else:
                    if value==k:moved=(k+1,1)
                    elif value==-(k+1):moved=(-k,-1)
            elif raising:
                if value==0:moved=(5,2)
                elif value==-5:moved=(0,-1)
            else:
                if value==5:moved=(0,1)
                elif value==0:moved=(-5,-2)
            if moved:
                nxt=list(sym);nxt[slot]=V.index(moved[0]);out[(tuple(sorted(nxt)),wedge)]+=coefficient*moved[1]
        for slot,index in enumerate(wedge):
            value=V[index];moved=None
            if root<4:
                if raising:
                    if value==k+1:moved=(k,1)
                    elif value==-k:moved=(-(k+1),-1)
                else:
                    if value==k:moved=(k+1,1)
                    elif value==-(k+1):moved=(-k,-1)
            elif raising:
                if value==0:moved=(5,2)
                elif value==-5:moved=(0,-1)
            else:
                if value==5:moved=(0,1)
                elif value==0:moved=(-5,-2)
            if moved:
                nxt=list(wedge);nxt[slot]=V.index(moved[0])
                if len(set(nxt))<4:continue
                sign=-1 if sum(nxt[a]>nxt[b] for a in range(4) for b in range(a+1,4))%2 else 1
                out[(sym,tuple(sorted(nxt)))]+=coefficient*moved[1]*sign
    return {k:v for k,v in out.items() if v}

def combine(states,coefficients):
    out=defaultdict(int)
    for state,c in zip(states,coefficients):
        for key,v in state.items():out[key]+=c*v
    return {k:v for k,v in out.items() if v}

def fifth(state):
    e4=lambda x:step(x,3,True)
    e5=lambda x:step(x,4,True)
    return combine([e5(e5(e4(state))),e5(e4(e5(state))),e4(e5(e5(state)))],[1,-2,1])

def main():
    d=json.loads(RELATION.read_text())
    basis=[(tuple(sym),tuple(wedge)) for sym,wedge in d['20100_weight_columns']]
    coeff=[Fraction(x) for x in d['highest_vector']]
    seed={key:int(2*c) for key,c in zip(basis,coeff) if c}
    assert seed and all(not step(seed,r,True) for r in range(5))
    paths=[tuple(p) for p in json.loads(PATHS.read_text())['final_paths']]
    factors=json.loads(SOURCE.read_text())['integer_path_coefficients']
    columns=[]
    for path in paths:
        state=seed
        for root in path:state=step(state,root,False)
        columns.append(state)
    field=combine(columns,factors)
    assert field and all(not step(field,r,True) for r in range(4)) and not fifth(field)
    physical=((5,5,5),(0,1,2,5))
    value=field.get(physical,0)
    assert value!=0
    g=math.gcd(*field.values())
    receipt={'schema':'p06-grade20-q3-20100-abstract-clebsch-v1','passed':True,
             'source_highest_support':len(seed),'path_count':len(paths),
             'd5_highest_support':len(field),'d5_highest_gcd':g,
             'physical_longitudinal_coordinate':[list(physical[0]),list(physical[1])],
             'physical_longitudinal_coefficient':value,
             'physical_projection_nonzero':True,
             'source_and_target_five_raising_checks':True,
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (RELATION,PATHS,SOURCE)},
             'scope':'Abstract B5 20100 field-side nonzero projection of p=z^3,A=z wedge v1 wedge v2 wedge v3 onto D5 120 highest. The theta26 source payload has a free overall scalar for C_sigma/Fhat screening.'}
    OUT.write_text(json.dumps(receipt,sort_keys=True,indent=2)+'\n')
    print(OUT,sha(OUT),value,len(field))

if __name__=='__main__':main()
