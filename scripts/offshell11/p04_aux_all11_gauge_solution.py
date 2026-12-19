#!/usr/bin/env python3
"""Exact 11-irrep P04 solution with sampled minimal-gauge descent."""
from __future__ import annotations
import hashlib,json,random
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from verify_p04_first_slice_rank import rref
import p04_aux_all11_gauge_linear_screen as screen
import p04_aux_mixed_y_gauge_gate as gate
import p04_aux_mixed_gauge_linear_screen as six
import p04_aux_all11_gauge_separator_screen as extra
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json'
DIMS={'form0':1,'form1':11,'form2':55,'form3':165,'form4':330,'form5':462,
      'hook1':65,'hook2':429,'hook3':1430,'hook4':3003,'hook5':4290}

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rank(M,n):return len(rref(M,n)[1])

def main():
    raw=json.loads(six.FROZEN.read_text())
    frozen=[Fraction(int(x),32) for g in raw['groups'] for x in g['frozen_numerator_coordinates']]
    gauge=[[Fraction(x) for g in raw['groups'] for x in g[field]] for field in ('gauge_left_coordinates','gauge_right_coordinates')]
    files=six.FILES+[(name,rel) for name,r,rel in extra.FILES]
    cols=list(gauge);blocks=[];hashes={str(six.FROZEN.relative_to(ROOT)):sha(six.FROZEN)}
    for name,rel in files:
      p=ROOT/rel;d=json.loads(p.read_text());hashes[rel]=sha(p)
      start=len(cols)
      cols.extend([[Fraction(x) for g in d['groups'] for x in g['candidate_coordinates'][q]] for q in range(d['candidate_compositions'])])
      xnum=1 if name.startswith('hook') else 2
      blocks.append((name,start,len(cols),xnum,d['candidate_compositions']//xnum))
    n=len(cols);assert n==114
    rows=[[v[i] for v in cols] for i in range(37)]
    descriptors=[];rng=random.Random(2026103102)
    for alpha,beta,eps in [(0,2,17),(2,0,17)]+[(rng.randrange(32),rng.randrange(32),rng.randrange(32)) for _ in range(200)]:
      if alpha==beta:continue
      v=gate.vector(alpha,beta,eps)
      for u,s in [(u,s) for u in range(1,11) for s in range(32) if v[u*32+s]][:3]:
       row=six.candidate_row(alpha,beta,eps,u,s)
       for name,r,rel in extra.FILES:
         row.extend(extra.form_values(r,alpha,beta,eps,u,s) if name.startswith('form') else extra.hook_values(r,alpha,beta,eps,u,s))
       assert len(row)==n
       rows.append(row);descriptors.append((alpha,beta,eps,u,s))
    assert len(rows)==571 and len(descriptors)==534
    rhs=frozen+[Fraction(0)]*534
    reduced,pivots=rref([row+[b] for row,b in zip(rows,rhs)],n+1)
    assert len(pivots)==46 and n not in pivots
    coeff=[Fraction(0)]*n
    for i,p in enumerate(pivots):coeff[p]=reduced[i][-1]
    assert all(sum(a*b for a,b in zip(coeff,row))==target for row,target in zip(rows,rhs))
    # Select a complete 46-row witness of the full sampled linear system.
    _,row_pivots=rref([[row[j] for row in rows] for j in range(n)],len(rows))
    assert len(row_pivots)==46
    sub=[rows[i] for i in row_pivots]
    assert rank(sub,n)==46
    per=[]
    for name,start,end,xnum,ynum in blocks:
      A=[coeff[start+i*ynum:start+(i+1)*ynum] for i in range(xnum)]
      mat_rank=rank(A,ynum)
      per.append({'irrep':name,'dimension':DIMS[name],'X_hom':xnum,'Y_displayed_orders':ynum,
                  'coefficient_matrix':[[str(z) for z in row] for row in A],
                  'copies_for_this_solution':mat_rank,'bosonic_dimension_for_this_solution':mat_rank*DIMS[name],
                  'nonzero_terms':sum(bool(z) for row in A for z in row)})
    result={'passed':True,'old_old_rows':37,'unsym_transverse_rows':534,'candidate_gauge_columns':n,
            'exact_joint_rank':46,'exact_augmented_rank':46,
            'selected_independent_row_indices':row_pivots,
            'gauge_coefficients':[str(coeff[0]),str(coeff[1])],
            'per_irrep':per,
            'total_auxiliary_copies_for_this_solution':sum(x['copies_for_this_solution'] for x in per),
            'total_bosonic_dimension_for_this_solution':sum(x['bosonic_dimension_for_this_solution'] for x in per),
            'all_571_exact_equations_verified':True,
            'first_534_unsym_descriptors':descriptors,
            'input_sha256':hashes,
            'scope':'Exact solution of selected 534 unsym transverse rows plus complete 37D P04 old-old class. Not yet exhaustive Y K_A gauge descent at e0, global momentum, or full closure.'}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(result['total_auxiliary_copies_for_this_solution'],result['total_bosonic_dimension_for_this_solution'])
    print([(x['irrep'],x['copies_for_this_solution']) for x in per if x['copies_for_this_solution']])
if __name__=='__main__':main()
