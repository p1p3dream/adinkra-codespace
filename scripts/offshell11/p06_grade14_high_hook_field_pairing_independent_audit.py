#!/usr/bin/env python3
"""Independent E3 Clebsch and invariant pairing replay for grade14 high hooks."""

from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"docs/11d-offshell-work/P06"
OUT=BASE/"actual-image-curvature-fourform-grade14-high-hook-field-pairing-independent-audit.json"
V=(1,2,3,4,5,0,-5,-4,-3,-2,-1)


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def root_move(root,raising,value):
    j=root+1
    if root<4:
        if raising:
            if value==j+1:return j,1
            if value==-j:return -(j+1),-1
        else:
            if value==j:return j+1,1
            if value==-(j+1):return -j,-1
    elif raising:
        if value==0:return 5,2
        if value==-5:return 0,-1
    else:
        if value==5:return 0,1
        if value==0:return -5,-2
    return None


def act(state,root,raising=False):
    out=defaultdict(int)
    for (sym,ex),c in state.items():
        for pos,i in enumerate(sym):
            moved=root_move(root,raising,V[i])
            if moved:
                y=list(sym);y[pos]=V.index(moved[0]);out[(tuple(sorted(y)),ex)]+=c*moved[1]
        for pos,i in enumerate(ex):
            moved=root_move(root,raising,V[i])
            if moved:
                y=list(ex);y[pos]=V.index(moved[0])
                if len(set(y))<len(y):continue
                parity=sum(y[a]>y[b] for a in range(len(y)) for b in range(a+1,len(y)))
                out[(sym,tuple(sorted(y)))]+=c*moved[1]*(-1 if parity&1 else 1)
    return {k:v for k,v in out.items() if v}


def add(a,b,scale=1):
    out=defaultdict(int)
    for k,v in a.items():out[k]+=v
    for k,v in b.items():out[k]+=scale*v
    return {k:v for k,v in out.items() if v}


def d5_fifth(state):
    e4=lambda s:act(s,3,True)
    e5=lambda s:act(s,4,True)
    return add(add(e5(e5(e4(state))),e5(e4(e5(state))),-2),e4(e5(e5(state))))


def pair(state,physical):
    sym_target,ex_target=physical
    total=Fraction(0)
    hits=[]
    for (sym,ex),c in state.items():
        opposite_sym=tuple(sorted(10-i for i in sym))
        if opposite_sym!=sym_target:continue
        unsorted=[10-i for i in ex]
        inversion=sum(unsorted[a]>unsorted[b] for a in range(3) for b in range(a+1,3))
        metric_sign=(-1)**sum(i==5 for i in sym+ex)
        opposite_ex=tuple(sorted(unsorted))
        # Physical ex=(v1,v2,v3), so the complementary isotropic
        # opposite ex is (w1,w2,w3)=(10,9,8), in sorted labels 8,9,10.
        if opposite_ex!=(8,9,10):continue
        # Evaluate the exterior Gram determinant directly.
        m=[[Fraction(1,2) if i!=5 and j==10-i else Fraction(1) if i==j==5 else Fraction(0)
            for j in opposite_ex] for i in ex_target]
        det=sum(((-1 if perm in ((0,2,1),(1,0,2),(2,1,0)) else 1)
                 *m[0][perm[0]]*m[1][perm[1]]*m[2][perm[2]])
                for perm in ((0,1,2),(0,2,1),(1,0,2),(1,2,0),(2,0,1),(2,1,0)))
        value=c*metric_sign*(-1 if inversion&1 else 1)
        total+=value*det
        hits.append((list(sym),list(ex),value,str(det)))
    return total,hits


def main():
    result={}
    for label,degree in (("q4-theta22-30100",3),("q5-theta24-30010",4)):
        path=BASE/f"actual-image-curvature-fourform-grade14-{label}-source.json"
        p=json.loads(path.read_text())
        if degree==3:
            seed={((0,0,0),(0,1,2)):1}
        else:
            seed={(tuple(x["sym"]),tuple(x["wedge"])):x["coefficient"]
                  for x in p["abstract_highest_seed"]}
        assert seed and all(not act(seed,r,True) for r in range(5))
        assert all(len(sym)==degree and len(ex)==3 for sym,ex in seed)
        field=defaultdict(int)
        for roots,coeff in zip(p["D5_paths"],p["integer_path_coefficients"]):
            if not coeff:continue
            col=seed
            for root in roots:col=act(col,root,False)
            for key,v in col.items():field[key]+=coeff*v
        field={k:v for k,v in field.items() if v}
        assert field and all(not act(field,r,True) for r in range(4))
        assert not d5_fifth(field)
        physical=((5,)*degree,(0,1,2))
        coordinate=field.get(physical,0)
        invariant,hits=pair(field,physical)
        assert coordinate==p["physical_coordinate"]
        assert str(invariant)==p["opposite_invariant_pairing"]
        assert invariant and len(hits)==len(p["pairing_hits"])
        result[label]={"source_sha256":sha(path),"seed_terms":len(seed),
                       "D5_paths":len(p["D5_paths"]),"field_support":len(field),
                       "physical_coordinate":coordinate,"opposite_pairing":str(invariant),
                       "pairing_hits":hits}
    report={"schema":"p06-grade14-high-hook-field-pairing-independent-audit-v1",
            "passed":True,"channels":result,
            "scope":"Independent E3 H3/H4 times Lambda3 Chevalley path replay and exact opposite-weight invariant pairing for grade14 30100/30010 longitudinal source. This certifies nonzero field projection up to Hom scale, not C_sigma, Fhat, selector or global polynomial descent."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"receipt":str(OUT.relative_to(ROOT)),"sha256":sha(OUT),
                      "pairings":{k:v["opposite_pairing"] for k,v in result.items()}}))


if __name__=="__main__":main()
