#!/usr/bin/env python3
"""Exact Y_alpha X_beta K_psi(e0) transverse-gauge compatibility screen."""
from __future__ import annotations
import hashlib,json,random
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations,combinations_with_replacement,permutations
from pathlib import Path
from certify_charge_channel_basis import product
from p04_aux330_composition_screen import gamma_data,word,ETA,IDENTITY
from p04_aux_hook_projector import hook
from p04_aux65_composition_screen import source_coefficients as h1_source
ROOT=Path(__file__).resolve().parents[2]
SOLUTION=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031/solution_receipt.json'
OUT=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031/y_gauge_receipt.json'
G,C=gamma_data();DEN=38720
FORM_ORDERS=list(permutations('Apu'))
H1_ORDERS=list(permutations('abpu'))
HOOK_ORDERS=[('A','p','i','u'),('A','p','u','i'),('i','p','u','A'),('p','A','u','i')]
INDEX={f'form{r}':list(combinations(range(11),r)) for r in (1,2,3)}
INDEX['hook1']=list(combinations_with_replacement(range(11),2))
for k in (2,3):INDEX[f'hook{k}']=[(i,J) for i in range(11) for J in combinations(range(11),k)]
S=json.loads(SOLUTION.read_text())
COEFF={x['irrep']:[[int(Fraction(v)*DEN) for v in row] for row in x['coefficient_matrix']]
       for x in S['per_irrep']}
assert all(len(A)==(1 if name.startswith('hook') else 2) for name,A in COEFF.items())

def form_pair(axes,s):return product(C,word(G,axes))[s]

@lru_cache(maxsize=None)
def sources(name,eps,beta):
    out=[];v=0
    if name.startswith('form'):
      for j,tri in enumerate(INDEX[name]):
        for kind in (0,1):
          if kind==0:
            if v not in tri:continue
            pos=tri.index(v);other=tri[:pos]+tri[pos+1:]
            got,z=form_pair(other,eps)
            z*=ETA[v]*(-1 if pos%2 else 1)
          else:
            if v in tri:continue
            got,z=form_pair((v,)+tri,eps)
          if got==beta and z:out.append((kind,j,z))
    elif name=='hook1':
      for j,got,z in h1_source(C,G,v,eps):
        if got==beta and z:out.append((0,j,z))
    else:
      k=int(name[-1])
      for j,(i,J) in enumerate(INDEX[name]):
        z=hook(k,i,J,v,eps).get(beta,0)
        if z:out.append((0,j,z))
    return tuple(out)

@lru_cache(maxsize=250000)
def y_word(name,j,order,u):
    idx=INDEX[name][j]
    if name.startswith('form'):
      factors={'A':word(G,idx),'p':G[0],'u':G[u]}
      metric=ETA[u]
      for a in idx:metric*=ETA[a]
    elif name=='hook1':
      a,b=idx;factors={'a':G[a],'b':G[b],'p':G[0],'u':G[u]}
      metric=ETA[u]*ETA[a]*ETA[b]
    else:
      i,J=idx;factors={'A':word(G,J),'i':G[i],'p':G[0],'u':G[u]}
      metric=ETA[u]*ETA[i]
      for a in J:metric*=ETA[a]
    act=IDENTITY
    for x in order:act=product(act,factors[x])
    return tuple((t,metric*z) for t,z in act)

def accumulate_y(out,name,j,order,alpha,xvalue):
    for u in range(11):
      t,z=y_word(name,j,order,u)[alpha]
      if name=='hook1' and INDEX[name][j][0]!=INDEX[name][j][1]:
        # The dual symmetric basis includes both ordered orientations.
        a,b=INDEX[name][j]
        factors={'a':G[b],'b':G[a],'p':G[0],'u':G[u]}
        act=IDENTITY
        for x in order:act=product(act,factors[x])
        t2,z2=act[alpha];z2*=ETA[u]*ETA[a]*ETA[b]
        out[u*32+t2]+=xvalue*z2
      out[u*32+t]+=xvalue*z

def vector(alpha,beta,eps):
    out=[0]*352
    for name,A in COEFF.items():
      orderlist=FORM_ORDERS if name.startswith('form') else H1_ORDERS if name=='hook1' else HOOK_ORDERS
      for kind,j,xval in sources(name,eps,beta):
        for q,order in enumerate(orderlist):
          coeff=A[kind][q]
          if coeff:accumulate_y(out,name,j,order,alpha,coeff*xval)
    return out

def main():
    samples=[(0,1,0),(1,0,0),(0,2,17),(2,0,17),(7,13,23),(13,7,23)]
    rng=random.Random(20261031)
    samples += [(rng.randrange(32),rng.randrange(32),rng.randrange(32)) for _ in range(32)]
    first_transverse=None;symmetric_fail=None;checked=0;support=0;maxabs=0
    for alpha,beta,eps in samples:
      a=vector(alpha,beta,eps);b=vector(beta,alpha,eps)
      checked+=1
      for u in range(1,11):
       for s in range(32):
        x=a[u*32+s];support+=bool(x);maxabs=max(maxabs,abs(x))
        if x and first_transverse is None:first_transverse=(alpha,beta,eps,u,s,x)
        if x+b[u*32+s] and symmetric_fail is None:
          symmetric_fail=(alpha,beta,eps,u,s,x,b[u*32+s])
    # The abstract P04 coordinate fit should force symmetric transverse zero.
    assert symmetric_fail is None,symmetric_fail
    assert first_transverse is not None
    receipt={'passed':True,'sampled_charge_gauge_triplets':checked,
             'sampled_transverse_nonzero_cells':support,'max_abs_integer_numerator':maxabs,
             'first_nonzero_transverse_witness':first_transverse,
             'symmetric_P04_descent_sample_fail':None,
             'common_solution_coefficient_denominator':DEN,
             'minimal_KA_image_rank_at_e0':352,
             'Y_KA_lands_old_fermion_gauge':False,
             'scope':'Exact sampled unsymmetrized Y_alpha X_beta Kpsi(e0) for displayed six-irrep solution; a nonzero transverse cell disproves descent of minimal K_A into fixed old fermion gauge. Sampled symmetric controls do not replace full 528-channel proof.',
             'input_sha256':{str(SOLUTION.relative_to(ROOT)):hashlib.sha256(SOLUTION.read_bytes()).hexdigest()}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(first_transverse,checked,support,maxabs)
if __name__=='__main__':main()
