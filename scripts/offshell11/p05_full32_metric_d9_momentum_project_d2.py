#!/usr/bin/env python3
"""Read only new momentum-block gauge coordinates from sealed highest vectors."""
from pathlib import Path
from collections import defaultdict
import json
import p05_full32_metric_d9_momentum_scalar_gauges as Q
import p05_full32_metric_d9_momentum_tensor_gauges as T2
import p05_full32_metric_b8_curvature_pilot as Y
from p05_full32_metric_b8_traceless_shapovalov import read_highs
B,W,P,CAP=Q.B,Q.W,Q.P,Q.CAP
scale={5:-2*B.I,6:1,7:1}

def project(pp):
 out=defaultdict(dict)
 ee={}
 for k,v,w,q,e,g in pp:
  if k not in scale:continue
  if not e or not q:continue
  m=min(e);a=e[m];inv=pow(a,-1,P)
  signature=w,tuple(sorted((j,c*inv%P) for j,c in e.items()))
  ee[signature]=dict(signature[1])
  x=out[signature]
  for j,c in q.items():B.push(x,j,c*a*scale[k])
 return [(0,w,w,q,ee[z],()) for z,q in out.items() if q for w,_ in [z]]

if __name__=='__main__':
 f=Y.WeylFrame()
 pp=project(Q.packets(f,True)+Q.packets(f,False))
 print('packets',len(pp),'weights',len({q[2] for q in pp}),flush=True)
 proof=json.loads((Q.DOC/'p05_full32_metric_b8_curvature_pilot-20261203.json').read_bytes())['highest']
 h=(4,0,0,0,0)
 d=Path('/tmp/p05_curvature_pilot_20261203/40000')
 e,r=read_highs(d,h,f,proof)
 diag=dict(h=h,E=proof['E'],R=proof['R'],packets=len(pp))
 try:
  pl=Q.FactoredPlan(f,h,{q[2] for q in pp})
  rhs,u=T2.full_right(f,pl,r[0],pp,CAP)
  v,l=W.read_left(f,pl,e[0],pp,rhs,CAP-u['moves'])
  diag.update(D2_read=v[0],right=u,left=l,gram_work=pl.work)
 except RuntimeError as exc:diag['blocker']=repr(exc)
 print(json.dumps(diag,indent=2))
 Path('/tmp/p05_b8_project_d2_133153.json').write_text(json.dumps(diag,indent=2)+'\n')
