#!/usr/bin/env python3
"""Exact all-11-irrep P04 old-old plus minimal-gauge linear screen."""
from __future__ import annotations
import hashlib,json,random
from fractions import Fraction
from pathlib import Path
from verify_p04_first_slice_rank import rref
import p04_aux_mixed_y_gauge_gate as gate
import p04_aux_mixed_gauge_linear_screen as six
import p04_aux_all11_gauge_separator_screen as extra
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_linear_screen.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rank(M,n):return len(rref(M,n)[1])

def main():
    raw=json.loads(six.FROZEN.read_text())
    frozen=[Fraction(int(x),32) for g in raw['groups'] for x in g['frozen_numerator_coordinates']]
    gauge=[[Fraction(x) for g in raw['groups'] for x in g[field]] for field in ('gauge_left_coordinates','gauge_right_coordinates')]
    cols=list(gauge);labels=['gauge_left','gauge_right'];hashes={str(six.FROZEN.relative_to(ROOT)):sha(six.FROZEN)}
    for name,rel in six.FILES+[(name,rel) for name,r,rel in extra.FILES]:
      p=ROOT/rel;d=json.loads(p.read_text());hashes[rel]=sha(p)
      for q in range(d['candidate_compositions']):
        cols.append([Fraction(x) for g in d['groups'] for x in g['candidate_coordinates'][q]])
        labels.append(f'{name}:{q}')
    n=len(cols);assert n==114
    base=[[v[i] for v in cols] for i in range(37)]
    canonical=[Fraction(0)]*n
    solved=json.loads(gate.SOLUTION.read_text())
    canonical[0]=Fraction(solved['gauge_coefficients']['gauge_left_coordinates'])
    canonical[1]=Fraction(solved['gauge_coefficients']['gauge_right_coordinates'])
    offset=2
    for name,A in gate.COEFF.items():
      for row in A:
       for z in row:canonical[offset]=Fraction(z,gate.DEN);offset+=1
    assert offset==70
    assert all(sum(a*b for a,b in zip(canonical,row))==frozen[i] for i,row in enumerate(base))
    rng=random.Random(2026103102);rows=[];descriptors=[]
    for alpha,beta,eps in [(0,2,17),(2,0,17)]+[(rng.randrange(32),rng.randrange(32),rng.randrange(32)) for _ in range(200)]:
      if alpha==beta:continue
      v=gate.vector(alpha,beta,eps)
      spots=[(u,s) for u in range(1,11) for s in range(32) if v[u*32+s]]
      for u,s in spots[:3]:
        row=six.candidate_row(alpha,beta,eps,u,s)
        for name,r,rel in extra.FILES:
          row.extend(extra.form_values(r,alpha,beta,eps,u,s) if name.startswith('form')
                     else extra.hook_values(r,alpha,beta,eps,u,s))
        assert len(row)==n
        assert sum(a*b for a,b in zip(canonical,row))*gate.DEN==v[u*32+s]
        rows.append(row);descriptors.append((alpha,beta,eps,u,s))
    M=base+rows;rhs=frozen+[Fraction(0)]*len(rows)
    r=rank(M,n);rf=rank([row+[b] for row,b in zip(M,rhs)],n+1)
    assert rf>=r
    first_bad=None
    if rf>r:
      lo,hi=0,len(rows)
      while lo+1<hi:
        mid=(lo+hi)//2;A=base+rows[:mid]
        rr=rank(A,n);rff=rank([row+[b] for row,b in zip(A,frozen+[Fraction(0)]*mid)],n+1)
        if rff>rr:hi=mid
        else:lo=mid
      first_bad=hi
    result={'passed':True,'candidate_columns':n,'base_old_old_rows':37,
            'unsym_transverse_rows_tested':len(rows),'joint_rank':r,'joint_rank_with_frozen':rf,
            'frozen_compatible_with_sampled_minimal_gauge':rf==r,
            'first_inconsistent_prefix_length':first_bad,
            'first_inconsistent_descriptor':descriptors[first_bad-1] if first_bad else None,
            'canonical_six_irrep_adapter_controls_all_rows':True,
            'input_sha256':hashes,
            'scope':'Complete 11 X0-irrep candidate linear span with arbitrary copies, fixed P04 old-old laws and fixed old fermion gauge. An inconsistent finite prefix is a bounded no-go for minimal auxiliary-gauge descent; a consistent sample is not an existence theorem.'}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(len(rows),r,rf,first_bad)
if __name__=='__main__':main()
