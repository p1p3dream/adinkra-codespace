#!/usr/bin/env python3
"""Fixed-H second-homotopy test on the new 36 inputs only."""
import json,shutil,subprocess
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory
import p05_full32_cartan_missing_36_relative_bracket as D
import p05_full32_cartan_scalar_spinor_pair_coherence as Old

W=D.W
T,S,Q,A,B,G,L,cl,N,PT=W.T,W.S,W.Q,W.A,W.B,W.G,W.L,W.cl,W.N,W.PT
lin=W.lin;h=W.h
BR='d39504f84659bc3153998d957d6af2fafc00daeea5be273bd971a0de0b17a72d'
maps=cl.pc.label_maps()[:8]

def cpmap(C,down):
 # Physical charge i on 36 to physical scalar spinor label u. Then dualize
 # this input label for the stored old H_i(s_chi), as well as the new charge.
 col=defaultdict(dict)
 for i,row in enumerate(C):
  for (a,u),v in row.items():col[i,u][0,0,(),a]=v
 out=defaultdict(list)
 for (i,u),v in col.items():
  for (_,_,_,w),c in down(v).items():
   out[15-u].append((w,15-i,c*h[i]*h[u]))
 return out

def saved_r(exe,ws,a36,proj):
 null=A.read('missing_36_spinor_return',D.NULL)
 reg=A.read('missing_36_spinor_regular',D.REGULAR)
 blocks=[]
 for x,y in zip(null['results'],reg['results']):
  ty=x['type']; assert y['type']==ty and y['r_sha256']==x['primitive_sha256']
  ww,act,down,up=W.reduction(ty,proj[ty],ws,a36,with_lift=True)
  gs=S.groups(N.gs,act)
  cc=[]
  for r in range(2):
   z,prof=S.panel(1,r,2,ww,gs,W.dim(1,2,r,ty),exe,spinor=True)
   assert prof==x['source_profiles'][r]
   cc+=z
  r=lin(map(F,x['coefficients']),[cc[i] for i in x['indices']])
  assert A.digest(r)==x['primitive_sha256']
  blocks.append(up(r))
 return lin([1,1,1],blocks)

def os0(r,b,C):
 out=defaultdict(F)
 for (z,u,m,e),v in r.items():
  w,j=divmod(e,16);sg=(-1)**u.bit_count()
  for t in range(16):
   if t in m:continue
   i=15-t;l=(t,)+m;c=v*h[t]*sg*cl.pc.sign(l);n=tuple(sorted(l))
   out[z,u,n,w,i,j]-=c;out[z,u,n,w,j,i]-=c
 for (z,u,m,i,e),v in b.items():
  for w,j,c in C[e]:
   out[z,u,m,w,i,j]-=c*v;out[z,u,m,w,j,i]-=c*v
 return B.clean(out)

def os1(r):
 out=defaultdict(F)
 for (z,u,m,e),v in r.items():
  w,j=divmod(e,16);sg=(-1)**u.bit_count()
  for k,i in enumerate(m):
   n=m[:k]+m[k+1:];c=v*sg*(-1)**k
   out[z,u,n,w,i,j]-=c;out[z,u,n,w,j,i]-=c
 return B.clean(out)

def make_act(a36):
 rr=[a36(x) for x in maps]
 @lru_cache(None)
 def spin(s,u):return cl.pc.spinlift(maps[s],u)
 @lru_cache(None)
 def ext(s,m):return B.exterior(m,maps[s])
 def act(s,x):
  Y=defaultdict(F);g=maps[s]
  for (r,u,m,w,i,j),v in x.items():
   for u1,c in spin(s,u).items():Y[r,u1,m,w,i,j]+=v*c
   for m1,c in ext(s,m).items():Y[r,u,m1,w,i,j]+=v*c
   for w1,c in rr[s][w].items():Y[r,u,m,w1,i,j]+=v*c
   for i1,c in g[i].items():Y[r,u,m,w,i1,j]+=v*c
   for j1,c in g[j].items():Y[r,u,m,w,i,j1]+=v*c
  return B.clean(Y)
 return act

def reconstruct(x,a,act):
 vv={a:x};q=[a]
 for i in q:
  for s,m in enumerate(maps):
   for j,c in m[i].items():
    if j not in vv:
     vv[j]=lin([1/F(c)],[act(s,vv[i])])
     q.append(j)
 assert len(vv)==16
 for i,z in vv.items():
  for s,m in enumerate(maps):
   assert act(s,z)==lin(m[i].values(),[vv[j] for j in m[i]])
 return vv

def active(x,j):
 z=defaultdict(F)
 for (r,u,m,w,k,l),c in x.items():
  for v,b in cl.pc.g(j,u).items():z[r,v,m,w,k,l]+=c*b
 return B.clean(z)
def radical(x,j):
 z=defaultdict(F)
 for (r,u,m,w,k,l),c in x.items():
  if j not in m:
   q=(j,)+m
   z[1,u,tuple(sorted(q)),w,k,l]+=c*cl.pc.sign(q)*(-1)**u.bit_count()
 return B.clean(z)

def split_defect(q):
 # Ordered pair space is used, and values are symmetric. Its scalar,
 # 9 and 126 are distinguished by eigenvalues 0, 2, 5 of the trace-dual Casimir.
 gs=B.compact_lie()
 tr=[[sum(v*b.get((j,i),0) for (i,j),v in a.items()) for b in gs] for a in gs]
 co=[{j:F(v) for j,v in enumerate(a) if v} for a in tr]
 inv=[L.solve(co,{i:F(1)}) for i in range(36)]
 mats=[]
 for a in gs:
  A0=[{i:v for (i,j),v in a.items() if j==k} for k in range(16)]
  cols=[]
  for i,j in product(range(16),repeat=2):
   z=defaultdict(F)
   for k,c in A0[i].items():z[16*k+j]+=c
   for k,c in A0[j].items():z[16*i+k]+=c
   cols.append(B.clean(z))
  mats.append(cols)
 cas=[defaultdict(F) for _ in range(256)]
 for i,x in enumerate(inv):
  for j,c in enumerate(x):
   if c:
    for k,y in enumerate(S.matprod(mats[i],mats[j])):
     for l,v in y.items():cas[k][l]+=c*v
 cas=list(map(B.clean,cas))
 A0={(r,u,m,w,16*i+j):v for (r,u,m,w,i,j),v in q.items()}
 r={}
 for ty,e in ((1,0),(9,2),(126,5)):
  P0=A0
  for f in (0,2,5):
   if f!=e:P0=lin([F(1,e-f),F(-f,e-f)],[S.on_spectator(cas,P0),P0])
  if P0:
   k=min(P0);r[ty]=[k,str(P0[k])]
 return r

def solve(exe,checkpoint):
 br=A.read('missing_36_relative_bracket',BR)
 assert br['literal_return_skew'] and br['K_ordered_contraction']==-32
 C,_,_=W.gamma_return()
 ws,a36,down=T.representation(36)
 proj=W.spectral(B.compact_lie(),a36)
 r=saved_r(exe,ws,a36,proj)
 a,b=Old.lift_b(exe,B.compact_lie())
 C0=cpmap(C,down)
 y=os0(r,b,C0)
 y1=os1(r)
 S.note('first 36 pair defect supports',len(y),len(y1))
 assert all(len(m)==15+r for (r,u,m,w,i,j) in y)
 pa=min(i%16 for i,_ in PT if i>=16)
 pr=min(i for i,_ in PT if i<16)
 assert (pa,pr)==(8,0) and all(v==1 for _,v in PT)
 act=make_act(a36)
 va=reconstruct({k:v for k,v in y.items() if k[0]==0},pa,act)
 vr=reconstruct({k:v for k,v in y.items() if k[0]==1},pr,act)
 ka=-2*h[8]
 g=lin([1/F(ka),1/F(ka)],[active(va[8],7),active(va[7],8)])
 assert all(not act(s,g) for s in range(8))
 failures={}
 for k in range(32):
  target=vr[k] if k<16 else va[k-16]
  actual=radical(g,k) if k<16 else active(g,k-16)
  diff=lin([1,-1],[actual,target])
  if diff:failures[k]=split_defect(diff)
 out={'schema':'p05-full32-cartan-missing-36-pair-coherence-v1',
  'relative_bracket_sha256':BR,'regular_single_charge_sha256':D.REGULAR,
  'ordered_K_contraction':-32,'O_s_support':[len(y),len(y1)],
  'ghost_zero_candidate_support':len(g),'ghost_zero_candidate_sha256':A.digest(g),
  'all_32_lambda_coefficients_tested':True,'failure_by_lambda_and_pair_type':failures,
  'fixed_H_parameter_solves_at_null':not failures,
  'scope':'New 36 inputs only. Failure applies to these fixed first homotopies.'}
 if not failures:
  # d_B O(s_w) = -delta O(e_w) follows from the sealed individual maps,
  # the verified relative K, and the strict Cartan bracket; division then
  # verifies the field identity on every coefficient without a dense array.
  g1={(r,u,m,(36*16*w+16*i+j)):c for (r,u,m,w,i,j),c in g.items()}
  G1=W.D(g1)
  com={(r,u,m,e//576,(e%576)//16,e%16):c for (r,u,m,e),c in G1.items()}
  je=lin([1,-1],[com,y1])
  assert lin([1,-1],[active(g,8),{k:c for k,c in y.items() if k[0]==0}])=={}
  assert lin([1,-1],[radical(g,0),{k:c for k,c in y.items() if k[0]==1}])=={}
  assert lin([1,-1,-1],[com,je,y1])=={}
  out.update(regular_pair_pass=True,J_e_support=len(je),J_e_sha256=A.digest(je),
    parameter_normal_coefficients_checked=[0,1],
    field_identity='Coefficientwise by dO+Od=0 and torsion-free cancellation after the literal regular parameter check.')
 if checkpoint:checkpoint.write_text(json.dumps(out,indent=2)+'\n')
 return out

def main():
 import argparse
 ap=argparse.ArgumentParser()
 ap.add_argument('--checkpoint',type=Path)
 a=ap.parse_args()
 with TemporaryDirectory(prefix='p05-36-pair-') as dd:
  exe=str(Path(dd)/'kernel')
  cpp=Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')
  cc=shutil.which('c++') or shutil.which('clang++');assert cc
  subprocess.run([cc,'-O3','-std=c++17',str(cpp),'-o',exe],check=True)
  print(json.dumps(solve(exe,a.checkpoint),indent=2))
if __name__=='__main__':main()
