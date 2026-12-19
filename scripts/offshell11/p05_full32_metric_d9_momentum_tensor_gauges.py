#!/usr/bin/env python3
"""Read only new momentum-block gauge coordinates from sealed highest vectors."""
from collections import defaultdict
from pathlib import Path
import sys,json
import numpy as np
import p05_full32_metric_d9_momentum_scalar_gauges as Q
from p05_full32_metric_b8_traceless_shapovalov import read_highs,projection_form,weyl
B,W,P,CAP=Q.B,Q.W,Q.P,Q.CAP

def full_right(F,plan,rv,packets,limit):
 by=defaultdict(dict)
 for k,(_,_,w,q,_,_) in enumerate(packets):
  if w in plan.targets:
   by[w][k]=weyl(F,{(*t,p):c*x%P for t,c in q.items() for p,x in F.polar.items()})
 needed={n for w in by for n in plan.nodes[w]}
 for j in list(needed):
  while plan.path[j][1]>=0:
   j=plan.path[j][1];needed.add(j)
 child=defaultdict(list)
 for j in sorted(needed):child[plan.path[j][1]].append(j)
 rows=defaultdict(dict);moves=peak=0
 def visit(j,v,held):
  nonlocal moves,peak
  held+=len(v)
  if held>2_000_000:raise RuntimeError(('full tensor live cap',plan.H,held,j))
  peak=max(peak,held)
  for k,q in by.get(plan.path[j][0],{}).items():
   c=projection_form(F,q,v)
   if c:rows[k][j]=c
  for n in child[j]:
   r=-B.ROOTS[plan.path[n][2]];d={}
   for a,c in v.items():
    zs=F.act(a,r);moves+=len(zs)
    if moves>limit:raise RuntimeError(('full tensor right move cap',plan.H,moves,n))
    for q,t in zs.items():B.push(d,q,c*t)
   if d:visit(n,d,held)
 inv=pow(projection_form(F,rv,weyl(F,rv)),-1,P)
 for j in child[-1]:visit(j,rv,0)
 rhs=defaultdict(dict)
 for w,qq in by.items():
  nodes=plan.nodes[w];ids=list(qq)
  Y=np.array([[rows[k].get(j,0)*inv%P for k in ids] for j in nodes],dtype=np.int64)
  X=Y if isinstance(plan.Gi[w],np.ndarray) and len(nodes)==1 and plan.Gi[w][0,0]==1 else plan.solve_packets(w,Y)
  for j,v in zip(nodes,X):
   for k,c in zip(ids,v):
    if c:rhs[j][k]=int(c)
 return rhs,dict(moves=moves,peak=peak,paths=len(needed),norm_inverse=inv)

if __name__=='__main__':
 F=B.Frame(); pp=Q.packets(F,True)+Q.packets(F,False)
 D=Q.DOC
 proof={r['weight']:r['proof'] for r in json.loads((D/'p05_full32_metric_b8_traceless_block-20261203.json').read_text())['blocks']}
 base=Path('/tmp')
 out=[]
 for sid in (sys.argv[1:] or ['22000','22100','22200','22210','22111','21111']):
  sh=proof[sid];h=tuple(map(int,sid))
  try:
   opts=[p for p in base.glob(f'p05*/{sid}/E-highest.out') if Q.digest(p)==sh['E']['output_sha256'] and Q.digest(p.with_name('R-highest.out'))==sh['R']['output_sha256']]
   assert opts,(sid,sh['E']['output_sha256'],sh['R']['output_sha256'])
   ee,rr=read_highs(opts[0].parent,h,F,sh)
   pl=Q.FactoredPlan(F,h,{q[2] for q in pp})
   moves=0;cols=[]
   for j,r in enumerate(rr):
    p,a=full_right(F,pl,r,pp,CAP-moves)
    moves+=a['moves']
    for i,e in enumerate(ee):
     x,z=W.read_left(F,pl,e,pp,p,CAP-moves)
     moves+=z['moves']
     cols.append(dict(pair=[i,j],values=x[:8],right=a,left=z))
   out.append(dict(h=h,cols=cols,moves=moves,source={'E':sh['E'],'R':sh['R']},gram_work=pl.work))
   print(h,moves,[c['values'] for c in cols],flush=True)
  except (AssertionError,RuntimeError) as err:
   out.append(dict(h=h,error=repr(err)));print(h,repr(err),flush=True)
  Path('/tmp/p05_b8_s2_gauges_133153_result.json').write_text(json.dumps(out,indent=2)+'\n')
