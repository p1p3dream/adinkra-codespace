#!/usr/bin/env python3
"""Read only new momentum-block gauge coordinates from sealed highest vectors."""
from itertools import combinations,product
from collections import defaultdict
from pathlib import Path
from math import prod
import json
import numpy as np
import p05_full32_metric_b8_traceless_block as B
import p05_full32_metric_b8_traceless_weyl as W
from p05_full32_metric_b8_traceless_factor import FactoredPlan
from p05_full32_metric_b8_scalar_seal import digest
import p05_full32_metric_d9_momentum_block as M
P,T,WW,ROOTS=B.P,B.T,B.WW,B.ROOTS
CAP=15_000_000
DOC=M.P.DIR
BS=B.B
DATA=json.loads((DOC/'p05_full32_metric_b8_scalar_block-20261203.json').read_bytes())
BASE=Path('/tmp/p05_metric_b8_scalar_dfs_20261203')
ROWS=[(0,1,2,4,6,7,17,19)]+[tuple(range(6))+q for q in ((17,20),(17,22),(19,20),(19,22),(24,29),(24,31),(26,29))]

def high(f,h,side,meta):
 w=B.ew(tuple(2*x for x in h)); k=''.join(map(str,h)); nm=f'{side}-{k}-highest.out'
 wanted=meta['output_sha256']
 kept=[p for p in (BASE/nm,*Path('/tmp').glob('p05_metric_b8_scalar*20261203/'+nm)) if p.exists() and digest(p)==wanted]
 assert kept,(h,side,wanted)
 inds=(f.F.E_bywt if side=='E' else f.F.R_bywt)[w]
 p=kept[0]
 assert digest(p.with_suffix('.in'))==meta['input_sha256']
 out=[]
 for line in p.read_text().splitlines()[2:]:
  j,*v=map(int,line.split())
  assert len(v)==len(inds) and v[j]==1
  if side=='R':
   # These right vectors are constructed in the extremal slice; they must
   # also satisfy every pure-spinor trace upstairs, not just the active one.
   z={}
   for k,c in zip(inds,v):
    if not c:continue
    for i,j in combinations(range(3),2):
     for mu,H in enumerate(f.F.Qgamma):
      B.push(z,(mu,k[3-i-j],k[3]),c*H[k[i],k[j]])
   assert not z
  out.append({k:c for k,c in zip(inds,v) if c})
 return out,wanted

def packets(F,plus,words=ROWS,*,literal=False):
 g=W.LiteralWeyl(F)
 cols=T.signs_dense(F.F.Xi.T)
 aa=[(i,int(c)) for i,c in enumerate(F.F.a) if c]
 spec=cols[20]
 cov={};ds={}
 C=F.F.C; cp=list(map(int,np.argmax(abs(C),axis=0)))
 cs=[int(C[cp[i],i]) for i in range(32)]
 def exterior(word):
  if word in cov:return cov[word]
  d={0:1}
  for j in word:
   n={}
   for m,c in d.items():
    for k,v in cols[j]:
     if not m>>cp[k]&1:B.push(n,m|1<<cp[k],c*v*cs[k]*T.sign_insert(m,cp[k]))
   d=n
  ans=defaultdict(dict)
  for m,c in d.items():ans[sum(WW[j] for j in T.subsets(m))][m]=c
  cov[word]=ans
  return ans
 def der(j):
  if j in ds:return ds[j]
  ans=defaultdict(dict)
  for x,y,z,(v,h) in product(aa,aa,cols[j],spec):
   r=(*sorted((x[0],y[0],z[0])),v)
   B.push(ans[sum(WW[q] for q in r)],r,3*h*x[1]*y[1]*z[1])
  ds[j]=ans
  return ans
 out=[]
 for k,word in enumerate(words):
  for u,au in ((16,1),(18,B.I)):
   w,s=M.insertion(word,u)
   for j in w:
    if (j>=16)!=plus:continue
    t=tuple(i for i in w if i!=j)
    sj=(-1)**sum(i<j for i in t)
    q0=der(j);e0=exterior(t)
    for v in sorted(q0.keys()&e0.keys()):
     d,gs,U,Ui=g.transport(v)
     if literal:
      q1={k:c*au*s*sj%P for k,c in q0[v].items()}
      out.append((k,v,v,q1,e0[v],()))
     else:
      q1={k:c*au*s*sj%P for k,c in g.poly(q0[v],U).items()}
      e1=g.exterior_covector(e0[v],U)
      out.append((k,v,d,q1,e1,gs))
 return out

def scalar_right(F,plan,rv,packets,limit):
 by=defaultdict(dict)
 for k,(_,_,w,q,_,_) in enumerate(packets):
  if w not in plan.targets:continue
  out={}
  for s,c in q.items():
   g=[F.geo['weyl_spin'][i] for i in s]
   t=(*sorted(i for i,d in g[:3]),g[-1][0])
   B.push(out,t,c*prod(d for i,d in g))
  by[w][k]=out
 needed={n for w in by for n in plan.nodes[w]}
 for j in list(needed):
  while plan.path[j][1]>=0:
   j=plan.path[j][1];needed.add(j)
 child=defaultdict(list)
 for j in sorted(needed):child[plan.path[j][1]].append(j)
 rows=defaultdict(dict); moves=peak=0
 def dot(v,q):return sum(c*k*v.get(t,0) for s,c in q.items() for t,k in [F.F.Rdual(s)])%P
 def visit(j,v,held):
  nonlocal moves,peak
  held+=len(v)
  if held>2_000_000:raise RuntimeError(('scalar-gauge right live cap',plan.H,held))
  peak=max(peak,held)
  for k,q in by.get(plan.path[j][0],{}).items():
   v0=dot(v,q)
   if v0:rows[k][j]=v0
  for n in child[j]:
   rot=F.F.down[plan.path[n][2]];q={}
   for a,c in v.items():
    zs=BS.sym_act(a,rot);moves+=len(zs)
    if moves>limit:raise RuntimeError(('scalar-gauge right move cap',plan.H,moves,n))
    for z,d in zs.items():B.push(q,z,c*d)
   assert q
   visit(n,q,held)
 anti={}
 for s,c in rv.items():
  g=[F.geo['weyl_spin'][i] for i in s]
  B.push(anti,(*sorted(i for i,d in g[:3]),g[-1][0]),c*prod(d for i,d in g))
 inv=pow(dot(rv,anti),-1,P)
 for j in child[-1]:visit(j,rv,0)
 rhs=defaultdict(dict)
 for w,Tq in by.items():
  nodes=plan.nodes[w]; ids=list(Tq)
  b0=np.array([[rows[k].get(j,0)*inv%P for k in ids] for j in nodes],dtype=np.int64)
  X=b0 if isinstance(plan.Gi[w],np.ndarray) and len(nodes)==1 and plan.Gi[w][0,0]==1 else plan.solve_packets(w,b0)
  for j,v in zip(nodes,X):
   for k,c in zip(ids,v):
    if c:rhs[j][k]=int(c)
 return rhs,dict(moves=moves,peak=peak,paths=len(needed),norm_inverse=inv)

if __name__=='__main__':
 F=B.Frame(); print('frame',flush=True)
 pp=[packets(F,b) for b in (True,False)]
 print('packets',list(map(len,pp)),flush=True)
 o=Path('/tmp/p05_b8_scalar_gauges_133153_result.json')
 output=json.loads(o.read_text()) if o.exists() else []
 done={(tuple(e['h']),e.get('projector')) for e in output}
 for g in DATA['modular_top']['scalar_top_blocks']:
  h=tuple(g['highest_weight'])
  try:
   e,eh=high(F,h,'E',g['stats']['highest_exterior'])
   r,rh=high(F,h,'R',g['stats']['highest_polynomial_spectator'])
   for spec,pk in zip(('active','radical'),pp):
    if (h,spec) in done:continue
    moves=0; dc=[]
    pl=FactoredPlan(F,h,{q[2] for q in pk})
    for j,right in enumerate(r):
     rr,pf=scalar_right(F,pl,right,pk,CAP-moves)
     moves+=pf['moves']
     for i,left in enumerate(e):
      q,c=W.read_left(F,pl,left,pk,rr,CAP-moves)
      moves+=c['moves']
      dc.append(dict(pair=[i,j],values=q[:len(ROWS)],left=c,right=pf))
    output.append(dict(h=h,projector=spec,E_hash=eh,R_hash=rh,work=moves,columns=dc))
    print(h,spec, moves,[c['values'] for c in dc],flush=True)
    o.write_text(json.dumps(output,indent=2)+'\n')
  except (AssertionError,RuntimeError) as err:
   output.append(dict(h=h,error=repr(err)))
   print(h,type(err).__name__,repr(err),flush=True)
  Path('/tmp/p05_b8_scalar_gauges_133153_result.json').write_text(json.dumps(output,indent=2)+'\n')
