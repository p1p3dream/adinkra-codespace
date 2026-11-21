#!/usr/bin/env python3
"""Compact exact seven-row separator for six-irrep gauge descent."""
from __future__ import annotations
import hashlib,json,random
from fractions import Fraction
from functools import reduce
from math import gcd,lcm
from pathlib import Path
from p04_aux330_composition_screen import nullspace
import p04_aux_mixed_gauge_linear_screen as screen
import p04_aux_mixed_y_gauge_gate as gate
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031/gauge_separator.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    raw=json.loads(screen.FROZEN.read_text())
    rhs=[Fraction(int(x),32) for g in raw['groups'] for x in g['frozen_numerator_coordinates']]+[Fraction(0)]*7
    gauge=[[Fraction(x) for g in raw['groups'] for x in g[field]] for field in ('gauge_left_coordinates','gauge_right_coordinates')]
    cols=list(gauge)
    for name,rel in screen.FILES:
      d=json.loads((ROOT/rel).read_text())
      cols.extend([[Fraction(x) for g in d['groups'] for x in g['candidate_coordinates'][q]] for q in range(d['candidate_compositions'])])
    assert len(cols)==70
    rows=[[v[i] for v in cols] for i in range(37)]
    witnesses=[];rng=random.Random(2026103102)
    for alpha,beta,eps in [(0,2,17),(2,0,17)]+[(rng.randrange(32),rng.randrange(32),rng.randrange(32)) for _ in range(100)]:
      if alpha==beta:continue
      v=gate.vector(alpha,beta,eps)
      spots=[(u,s) for u in range(1,11) for s in range(32) if v[u*32+s]]
      for u,s in spots[:3]:
        witnesses.append((alpha,beta,eps,u,s))
        rows.append(screen.candidate_row(alpha,beta,eps,u,s))
        if len(witnesses)==7:break
      if len(witnesses)==7:break
    assert len(rows)==44 and len(witnesses)==7
    left=nullspace(cols[:0]+[[rows[i][j] for i in range(44)] for j in range(70)],44)
    selected=next(v for v in left if sum(a*b for a,b in zip(v,rhs)))
    den=reduce(lcm,(x.denominator for x in selected),1)
    integral=[int(x*den) for x in selected]
    content=reduce(gcd,(abs(x) for x in integral),0)
    integral=[x//content for x in integral]
    if next(x for x in integral if x)<0:integral=[-x for x in integral]
    assert all(sum(integral[i]*rows[i][j] for i in range(44))==0 for j in range(70))
    value=sum(integral[i]*rhs[i] for i in range(44));assert value
    support={str(i):x for i,x in enumerate(integral) if x}
    # A one-entry candidate mutation breaks this exact annihilator.
    i=next(i for i in range(44) if integral[i]);j=next(j for j in range(70) if rows[i][j])
    assert sum(integral[t]*(rows[t][j]+int(t==i)) for t in range(44))==integral[i]
    result={'passed':True,'first_seven_unsym_rows':witnesses,'base_rows':37,'candidate_columns':70,
            'primitive_left_separator_nonzero_entries':support,'separator_support':len(support),
            'separator_on_frozen':str(value),'all_70_candidate_and_gauge_annihilations':True,
            'one_cell_mutation_detected':True,
            'scope':'Exact seven-row no-go for six listed irreps under minimal auxiliary gauge and fixed old fermion gauge; no statement about other irreps or enlarged fermion gauge graph.',
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (ROOT/'scripts/offshell11/p04_aux_mixed_gauge_linear_screen.py',ROOT/'scripts/offshell11/p04_aux_mixed_y_gauge_gate.py')}}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(len(support),value)
if __name__=='__main__':main()
