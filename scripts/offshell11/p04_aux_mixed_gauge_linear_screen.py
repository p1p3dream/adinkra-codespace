#!/usr/bin/env python3
"""Joint old-old P04 and minimal-aux-gauge linear compatibility screen."""
from __future__ import annotations
import hashlib,json,random
from fractions import Fraction
from pathlib import Path
from verify_p04_first_slice_rank import rref
import p04_aux_mixed_y_gauge_gate as gate
ROOT=Path(__file__).resolve().parents[2]
FROZEN=ROOT/'docs/11d-offshell-work/P04/charge-channels-20261030/frozen-defect-multiplicity.json'
OUT=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031/gauge_linear_screen.json'
FILES=[('form1','results/direct_splitting_p04_aux_form1_composition_20261031/receipt.json'),
 ('form2','results/direct_splitting_p04_aux55_composition_20261031/receipt.json'),
 ('form3','results/direct_splitting_p04_aux165_composition_20261031/receipt.json'),
 ('hook1','results/direct_splitting_p04_aux65_composition_20261031/receipt.json'),
 ('hook2','results/direct_splitting_p04_aux_hook2_20261031/composition_receipt.json'),
 ('hook3','results/direct_splitting_p04_aux_hook3_20261031/composition_receipt.json')]

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rank(M,n):return len(rref(M,n)[1])

def y_value(name,j,order,alpha,u,s):
    t,z=gate.y_word(name,j,order,u)[alpha]
    out=z if t==s else 0
    if name=='hook1' and gate.INDEX[name][j][0]!=gate.INDEX[name][j][1]:
      a,b=gate.INDEX[name][j]
      factors={'a':gate.G[b],'b':gate.G[a],'p':gate.G[0],'u':gate.G[u]}
      action=gate.IDENTITY
      for x in order:action=gate.product(action,factors[x])
      t,z=action[alpha]
      if t==s:out+=z*gate.ETA[u]*gate.ETA[a]*gate.ETA[b]
    return out

def candidate_row(alpha,beta,eps,u,s):
    result=[0,0]
    for name,_ in FILES:
      orders=gate.FORM_ORDERS if name.startswith('form') else gate.H1_ORDERS if name=='hook1' else gate.HOOK_ORDERS
      xnum=1 if name.startswith('hook') else 2
      values=[[0]*len(orders) for _ in range(xnum)]
      for kind,j,xval in gate.sources(name,eps,beta):
        for q,order in enumerate(orders):
          values[kind][q]+=xval*y_value(name,j,order,alpha,u,s)
      result.extend(z for row in values for z in row)
    return result

def main():
    raw=json.loads(FROZEN.read_text())
    frozen=[Fraction(int(x),32) for g in raw['groups'] for x in g['frozen_numerator_coordinates']]
    gauge=[[Fraction(x) for g in raw['groups'] for x in g[field]] for field in ('gauge_left_coordinates','gauge_right_coordinates')]
    cols=list(gauge);names=['gauge_left','gauge_right'];hashes={str(FROZEN.relative_to(ROOT)):sha(FROZEN)}
    for name,rel in FILES:
      p=ROOT/rel;d=json.loads(p.read_text());hashes[rel]=sha(p)
      for q in range(d['candidate_compositions']):
       cols.append([Fraction(x) for g in d['groups'] for x in g['candidate_coordinates'][q]])
       names.append((name,q))
    n=len(cols);base=[[v[i] for v in cols] for i in range(37)]
    assert n==70
    canonical=[Fraction(0)]*2
    for name,A in gate.COEFF.items():canonical.extend(Fraction(z,gate.DEN) for row in A for z in row)
    assert len(canonical)==n
    assert all(sum(a*b for a,b in zip(canonical,row))==frozen[i] for i,row in enumerate(base)) is False
    # Gauge coefficients are fixed by the exact six-irrep receipt.
    solved=json.loads(gate.SOLUTION.read_text())
    canonical[0]=Fraction(solved['gauge_coefficients']['gauge_left_coordinates'])
    canonical[1]=Fraction(solved['gauge_coefficients']['gauge_right_coordinates'])
    assert all(sum(a*b for a,b in zip(canonical,row))==frozen[i] for i,row in enumerate(base))
    witnesses=[];rng=random.Random(2026103102)
    for alpha,beta,eps in [(0,2,17),(2,0,17)]+[(rng.randrange(32),rng.randrange(32),rng.randrange(32)) for _ in range(100)]:
      if alpha==beta:continue
      v=gate.vector(alpha,beta,eps)
      spots=[(u,s) for u in range(1,11) for s in range(32) if v[u*32+s]]
      for u,s in spots[:3]:
        row=candidate_row(alpha,beta,eps,u,s)
        assert len(row)==n
        lhs=sum(a*b for a,b in zip(canonical,row))
        assert lhs*gate.DEN==v[u*32+s]
        witnesses.append({'alpha':alpha,'beta':beta,'gauge_spinor':eps,'output_vector':u,'output_spinor':s,
                          'canonical_integer_numerator':v[u*32+s], 'candidate_row':row})
    full=base+[w['candidate_row'] for w in witnesses]
    rhs=frozen+[Fraction(0)]*len(witnesses)
    r=rank(full,n);rf=rank([row+[b] for row,b in zip(full,rhs)],n+1)
    assert rf>=r
    first_bad=None
    if rf>r:
      lo,hi=0,len(witnesses)
      while lo+1<hi:
        mid=(lo+hi)//2
        mat=base+[w['candidate_row'] for w in witnesses[:mid]]
        rr=rank(mat,n);rff=rank([row+[b] for row,b in zip(mat,frozen+[Fraction(0)]*mid)],n+1)
        if rff>rr:hi=mid
        else:lo=mid
      first_bad=hi
    receipt={'passed':True,'candidate_count':n-2,'gauge_lifts':2,'old_old_equations':37,
             'unsym_transverse_rows_tested':len(witnesses),'joint_rank':r,'joint_rank_with_frozen':rf,
             'frozen_compatible_with_sampled_minimal_gauge':rf==r,
             'first_inconsistent_prefix_length':first_bad,
             'first_inconsistent_witness':{k:v for k,v in witnesses[first_bad-1].items() if k!='candidate_row'} if first_bad else None,
             'canonical_witness_control_all_rows':True,
             'input_sha256':hashes,
             'scope':'Six-irrep linear product span only; arbitrary copies and product coefficients, fixed old-old laws and fixed old fermion gauge. Unsym minimal-K_A Y descent tested on exact selected rows; inconsistency is a valid bounded no-go, consistency is not a proof.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(len(witnesses),r,rf,first_bad)
if __name__=='__main__':main()
