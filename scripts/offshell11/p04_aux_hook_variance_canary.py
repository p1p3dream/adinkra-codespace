#!/usr/bin/env python3
"""Typed Spin(11) generator canary for tracefree-hook auxiliary maps."""
from __future__ import annotations
import argparse,hashlib,json,random
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from certify_charge_channel_basis import product
from p04_aux_hook_projector import gamma_data,hook,ETA
from p04_aux330_variance_canary import vector_action,spin_action
from p04_aux65_composition_screen import IDENTITY,word
ROOT=Path(__file__).resolve().parents[2]
G,C=gamma_data()
ORDERS=[('A','p','i','u'),('A','p','u','i'),('i','p','u','A'),('p','A','u','i')]

def add(out,key,z):
    out[key]+=z
    if not out[key]:del out[key]

def form_action(a,b,J,dual=True):
    out=defaultdict(int)
    for r,j in enumerate(J):
      for n,z in vector_action(a,b,j,dual):
       new=list(J);new[r]=n
       if len(set(new))<len(new):continue
       sign=-1 if sum(new[x]>new[y] for x in range(len(new)) for y in range(x+1,len(new)))%2 else 1
       add(out,tuple(sorted(new)),z*sign)
    return dict(out)

def X(k,beta,v,s):
    out={}
    for i in range(11):
      for J in combinations(range(11),k):
       z=hook(k,i,J,v,s).get(beta,0)
       if z:out[i,J]=z
    return out

def Y(order,alpha,i,J,p):
    out=defaultdict(int)
    for u in range(11):
      factors={'A':word(G,J),'i':G[i],'p':G[p],'u':G[u]}
      act=IDENTITY
      for x in order:act=product(act,factors[x])
      t,z=act[alpha];sgn=ETA[i]*ETA[u]
      for j in J:sgn*=ETA[j]
      add(out,(u,t),sgn*z)
    return dict(out)

def check_x(k,a,b,beta,v,s,dual=True):
    src=X(k,beta,v,s);lhs=defaultdict(int);rhs=defaultdict(int)
    for (i,J),z in src.items():
      for n,f in vector_action(a,b,i,dual):add(lhs,(n,J),z*f)
      for N,f in form_action(a,b,J,dual).items():add(lhs,(i,N),z*f)
    n,f=spin_action(G,a,b,beta)
    for key,z in X(k,n,v,s).items():add(rhs,key,f*z)
    for n,f in vector_action(a,b,v,False):
      for key,z in X(k,beta,n,s).items():add(rhs,key,f*z)
    n,f=spin_action(G,a,b,s)
    for key,z in X(k,beta,v,n).items():add(rhs,key,f*z)
    if dict(lhs)==dict(rhs):return None
    return ('X',k,a,b,beta,v,s,next((key,lhs[key],rhs[key]) for key in set(lhs)|set(rhs) if lhs[key]!=rhs[key]))

def check_y(k,a,b,order,alpha,i,J,p,dual=True):
    src=Y(order,alpha,i,J,p);lhs=defaultdict(int);rhs=defaultdict(int)
    for (u,s),z in src.items():
      for n,f in vector_action(a,b,u,False):add(lhs,(n,s),f*z)
      n,f=spin_action(G,a,b,s);add(lhs,(u,n),f*z)
    n,f=spin_action(G,a,b,alpha)
    for key,z in Y(order,n,i,J,p).items():add(rhs,key,f*z)
    for n,f in vector_action(a,b,i,dual):
      for key,z in Y(order,alpha,n,J,p).items():add(rhs,key,f*z)
    for N,f in form_action(a,b,J,dual).items():
      for key,z in Y(order,alpha,i,N,p).items():add(rhs,key,f*z)
    for n,f in vector_action(a,b,p,False):
      for key,z in Y(order,alpha,i,J,n).items():add(rhs,key,f*z)
    if dict(lhs)==dict(rhs):return None
    return ('Y',k,a,b,order,alpha,i,J,p,next((key,lhs[key],rhs[key]) for key in set(lhs)|set(rhs) if lhs[key]!=rhs[key]))

def main():
    parser=argparse.ArgumentParser();parser.add_argument('rank',type=int,choices=(2,3,4,5));a=parser.parse_args();k=a.rank
    rng=random.Random(4292026+k);checks={'X':0,'Y':0};first_bad=None
    for x,y in combinations(range(11),2):
      for _ in range(8):
        beta,v,s=rng.randrange(32),rng.randrange(11),rng.randrange(32)
        e=check_x(k,x,y,beta,v,s);checks['X']+=1
        if e and first_bad is None:first_bad=e
        i=rng.randrange(11);J=tuple(sorted(rng.sample(range(11),k)));p=rng.randrange(11)
        for order in ORDERS:
          e=check_y(k,x,y,order,beta,i,J,p);checks['Y']+=1
          if e and first_bad is None:first_bad=e
    # Wrong auxiliary primal variance is an exact mutation control.
    wrong=None
    for beta,v,s in [(0,0,0),(7,1,13),(21,6,3)]:
      wrong=check_x(k,0,1,beta,v,s,dual=False)
      if wrong:break
    if wrong is None:
      for i,J,p,alpha in [(0,tuple(range(k)),1,0),(1,tuple(range(k)),0,7)]:
        wrong=check_y(k,0,1,ORDERS[0],alpha,i,J,p,dual=False)
        if wrong:break
    assert wrong is not None
    receipt={'passed':first_bad is None,'first_bad':str(first_bad)[:1000] if first_bad else None,
             'rank':k,'checks':checks,'wrong_primal_auxiliary_mutation_detected':True,
             'wrong_primal_first_bad':str(wrong)[:500],
             'typed_basis':'old vector-spinor primal; auxiliary dual tracefree H_k subset of V* tensor Lambda^k V*; momentum primal',
             'proof_contract':'T=metric-raised source vector times C Gamma_k is equivariant; wedge and metric-trace Young projector are invariant; Clifford products and metric contractions in Y are equivariant; generator samples check exact convention branch.',
             'input_sha256':{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in [ROOT/'scripts/offshell11/p04_aux_hook_projector.py',ROOT/'scripts/offshell11/p04_aux_hook_degree01_screen.py']}}
    out=ROOT/f'results/direct_splitting_p04_aux_hook{k}_20261031/variance_canary.json';out.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(k,receipt['passed'],checks,receipt['first_bad'])
if __name__=='__main__':main()
