#!/usr/bin/env python3
"""Typed exact Lorentz covariance canary for the hook65 auxiliary."""
from __future__ import annotations
import hashlib, json, random, sys
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import p04_aux65_composition_screen as m
from p04_aux330_variance_canary import vector_action, spin_action
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/direct_splitting_p04_aux65_composition_20261031/variance_canary.json'
G,C=m.gamma_data()

def X(beta,v,s,i,j):
    out=0
    if i==v:
        t,z=m.form_spinor_pair(C,G,(j,),s);out+=11*m.ETA[v]*z*(t==beta)
    if j==v:
        t,z=m.form_spinor_pair(C,G,(i,),s);out+=11*m.ETA[v]*z*(t==beta)
    if i==j:
        t,z=m.form_spinor_pair(C,G,(v,),s);out-=2*m.ETA[i]*z*(t==beta)
    return out

def Y(order,alpha,pair,p):
    out=defaultdict(int)
    for u in range(11):
        for ordered in (pair, pair[::-1]) if pair[0]!=pair[1] else (pair,):
            for s in range(32):
                z=m.y_entry(G,order,ordered,p,u,alpha,s)
                if z:out[u,s]+=z
    return {k:v for k,v in out.items() if v}

def check_x(a,b,beta,v,s):
    t,f=spin_action(G,a,b,beta);q,z=spin_action(G,a,b,s)
    for i in range(11):
      for j in range(i,11):
        lhs=sum(f0*X(beta,v,s,k,j) for k in range(11) for n,f0 in vector_action(a,b,k,True) if n==i)
        lhs+=sum(f0*X(beta,v,s,i,k) for k in range(11) for n,f0 in vector_action(a,b,k,True) if n==j)
        rhs=f*X(t,v,s,i,j)+z*X(beta,v,q,i,j)
        rhs+=sum(f0*X(beta,n,s,i,j) for n,f0 in vector_action(a,b,v,False))
        if lhs!=rhs:return (a,b,beta,v,s,i,j,lhs,rhs)
    return None

def check_y(a,b,order,alpha,pair,p):
    lhs=defaultdict(int);rhs=defaultdict(int)
    for (u,s),x in Y(order,alpha,pair,p).items():
        for n,f in vector_action(a,b,u,False):lhs[n,s]+=f*x
        n,f=spin_action(G,a,b,s);lhs[u,n]+=f*x
    n,f=spin_action(G,a,b,alpha)
    for key,x in Y(order,n,pair,p).items():rhs[key]+=2*f*x
    # Raw ordered-pair action, then symmetrize the two orientations.
    n_in=1 if pair[0]==pair[1] else 2
    for pos in (0,1):
      for n,f in vector_action(a,b,pair[pos],True):
        pair2=list(pair);pair2[pos]=n;pair2=tuple(sorted(pair2))
        n_out=1 if pair2[0]==pair2[1] else 2
        factor=2*n_in//n_out
        for key,x in Y(order,alpha,pair2,p).items():rhs[key]+=factor*f*x
    for n,f in vector_action(a,b,p,False):
      for key,x in Y(order,alpha,pair,n).items():rhs[key]+=2*f*x
    for key in set(lhs)|set(rhs):
      if 2*lhs[key]!=rhs[key]:return (a,b,order,alpha,pair,p,key,2*lhs[key],rhs[key])
    return None

def main():
    # Individual raw Clifford words are covariant. Testing six varied orders
    # plus a full J01 basis is a reproducible finite canary, not a Hom proof.
    orders=[m.ORDERS[i] for i in (0,1,2,5,10,23)]
    rng=random.Random(6502026);checks={'X_sampled':0,'Y_sampled':0,'X_full_J01':0,'Y_full_J01':0}
    bad=None
    for a,b in combinations(range(11),2):
      for _ in range(8):
        beta,v,s=rng.randrange(32),rng.randrange(11),rng.randrange(32)
        e=check_x(a,b,beta,v,s);checks['X_sampled']+=1
        if e and bad is None:bad=('X_sampled',e)
        pair=m.PAIRS[rng.randrange(len(m.PAIRS))];p=rng.randrange(11)
        for order in orders:
          e=check_y(a,b,order,beta,pair,p);checks['Y_sampled']+=1
          if e and bad is None:bad=('Y_sampled',e)
    if '--sample-only' not in sys.argv:
      a,b=0,1
      for beta in range(32):
        for v in range(11):
          for s in range(32):
            e=check_x(a,b,beta,v,s);checks['X_full_J01']+=1
            if e and bad is None:bad=('X_full_J01',e)
      for alpha in range(32):
        for pair in m.PAIRS:
          for p in range(11):
            for order in orders:
              e=check_y(a,b,order,alpha,pair,p);checks['Y_full_J01']+=1
              if e and bad is None:bad=('Y_full_J01',e)
    result={'passed':bad is None,'first_bad':str(bad)[:1000] if bad else None,
            'checks':checks,'typed_basis':'old primal VxS, auxiliary dual Sym2_0(V*), momentum primal V',
            'source_sha256':hashlib.sha256((ROOT/'scripts/offshell11/p04_aux65_composition_screen.py').read_bytes()).hexdigest(),
            'scope':'Full J01 X basis and six Y Clifford orders on symmetric-pair domain; sampled all55 generators. Other Y words are algebraic order combinations on tracefree subspace.'}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(result['passed'],checks,result['first_bad'])
if __name__=='__main__':main()
