#!/usr/bin/env python3
"""Read only new momentum-block gauge coordinates from sealed highest vectors."""
from pathlib import Path
import json
import p05_full32_metric_d9_momentum_scalar_gauges as Q
import p05_full32_metric_d9_momentum_tensor_gauges as S
import p05_full32_metric_d9_momentum_project_d2 as J
import p05_full32_metric_b8_two_form_pilot as T
from p05_full32_metric_b8_traceless_shapovalov import read_highs,weyl
P=Q.P
out=[]
stop=False
for fam,sid in (('two_form','33100'),('symmetric_traceless','22100')):
 h=tuple(map(int,sid))
 if fam=='two_form':
  f=T.TwoFrame();S.weyl=T.bivector_weyl
  d=Path('/tmp/p05_s2_two_form_33100_20261203/33100')
  r0=json.loads((Q.DOC/'p05_full32_metric_b8_two_form_pilot-20261203.json').read_text())['highest']
  proof={'E':r0['left'],'R':r0['right']}
 else:
  f=Q.B.Frame();S.weyl=weyl
  d=Path('/tmp/p05_metric_b8_s2_frontier_20261203/'+sid)
  r0=json.loads((Q.DOC/'p05_full32_metric_b8_traceless_block-20261203.json').read_text())
  proof=next(q['proof'] for q in r0['blocks'] if q['weight']==sid)
 e,r=read_highs(d,h,f,proof)
 pp=J.project(Q.packets(f,True)+Q.packets(f,False))
 rec=dict(family=fam,highest=h,proof={'E':proof['E'],'R':proof['R']},packet_count=len(pp),columns=[])
 out.append(rec)
 try:
  plan=Q.FactoredPlan(f,h,{q[2] for q in pp})
  used=0
  for j,b in enumerate(r):
   rhs,pf=S.full_right(f,plan,b,pp,Q.CAP-used)
   used+=pf['moves']
   for i,a in enumerate(e):
    v,l=Q.W.read_left(f,plan,a,pp,rhs,Q.CAP-used)
    used+=l['moves']
    rec['columns'].append(dict(pair=[i,j],D2_read=v[0],right=pf,left=l))
    if v[0]:
     stop=True
     break
   if stop:break
  rec['total_moves']=used
 except RuntimeError as exc:rec['blocker']=repr(exc)
 print(json.dumps(rec),flush=True)
 Path('/tmp/p05_b8_projected_tail_133153.json').write_text(json.dumps(out,indent=2)+'\n')
 if stop:break
