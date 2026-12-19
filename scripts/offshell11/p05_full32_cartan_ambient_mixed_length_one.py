#!/usr/bin/env python3
"""Actual mixed ambient homotopies on the three remaining length-one inputs."""
import argparse,json,shutil,subprocess
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory
import p05_full32_cartan_ambient_mixed_vector_input as X
import p05_full32_cartan_scalar_spinor_pair_coherence as Old
import p05_full32_cartan_spinor_input_homotopies as J
import p05_full32_cartan_new_36_null_lorentz as L36
import p05_full32_cartan_simultaneous_relative_lorentz as Rel

C,E,T,S,A,B,L,N,cl,PT=X.C,X.E,X.T,X.S,X.A,X.B,X.L,X.N,X.cl,X.PT
W,R,P,O=X.W,X.R,X.C.P,X.C.O
lin=X.lin;d0=X.d0;D=X.D;h=W.h
TR='95f9a6422d5c494fc4d976dd73f333d686f4815ccf62c298407e74bcb65d0d71'
NP36='9a45f5932aea94f4280e7f4c97c96e070d1f8d5d9c04a1ff543f89061719c051'
ORDER=('vector_spinor','scalar_spinor','36')

def U(rad):return rad
def psv(rad):
 col={(i,j):c for j,x in enumerate(rad) for i,c in x.items()}
 return O.spec_mat(col)[:16]
def tensor(a,b):
 cols=[]
 for i,v in enumerate(a):
  for j,w in enumerate(b):
   y=defaultdict(F)
   for k,c in v.items():y[k*len(b)+j]+=c
   for k,c in w.items():y[i*len(b)+k]+=c
   cols.append(B.clean(y))
 return cols

def packA(a,b,c,n):return 16*(n*a+b)+c
def up_w(x,n,m,up):
 # x indexed a*n + reduced36; output a*81 + raw vector-pair index.
 out={}
 for a in range(m):
  q={(r,u,z,e%n):v for (r,u,z,e),v in x.items() if e//n==a}
  for (r,u,z,e),c in up(q).items():out[r,u,z,81*a+e]=c
 return out

def Hvs(exe):
 old=A.read('spinor_input_homotopies',TR)
 U=[v for r,k in enumerate((40,18)) for v in J.basis(r,k,exe)]
 v=lin(map(F,old['H_s_constant_coefficients']),U)
 assert A.digest(v)==old['H_s_evaluation_sha256']
 return v
def Gvs(exe):
 old=A.read('enlarged_null_parameter_spinors',C.PARN)
 ss,scale,inv=P.standard()
 assert all(v==1 for v in scale.values())
 out=defaultdict(F)
 for row in old['screens']:
  if row['input']!='vector_spinor':continue
  lo,hi=(0,16) if row['type']==16 else (16,144)
  Xs=[];g=P.groups(lo,hi)
  for r,d in enumerate((9,4) if lo==0 else (17,8)):
   x,p=S.panel(1,r,2,O.wfull[lo:hi],g,d,exe,spinor=True)
   assert p==row['genuine_source_profiles'][r];Xs+=x
  c=lin([F(z) for z in row['primitive_coefficients'][:len(Xs)]],Xs)
  assert A.digest(c)==row['primitive_sha256']
  for (r,u,m,j),v in c.items():
   for (a,e),co in O.bases[lo+j].items():out[r,u,m,16*a+inv[e]]+=co*v
 return B.clean(out)
def Hss(exe):
 a,b=Old.lift_b(exe,B.compact_lie())
 return {(r,u,m,16*k+j):v for (r,u,m,j,k),v in b.items()}
def G36(exe):
 old=A.read('new_36_null_lorentz',NP36)
 ws,act,down,up=T.reduced(36,with_lift=True)
 pj=L36.project(act);b=[]
 for row in old['parameter_channels']:
  ty=row['type'];ww,ar,_,uu=L36.reduce(ty,pj[ty],ws,act,with_lift=True)
  Y=[];g=S.groups(N.gs,ar)
  for r,nn in enumerate(L36.equiv_dimensions(ty)):
   z,p=S.panel(1,r,2,ww,g,nn,exe)
   assert p==row['incoming_profiles'][r];Y+=z
  sol=lin(map(F,row['coefficients']),[Y[i] if i<len(Y) else {} for i in row['source_columns']])
  assert A.digest(sol)==row['primitive_sha256']
  b.append(uu(sol))
 return up_w(lin([1,1,1],b),36,9,up)

def act_tensor(actions,n):
 tables=[[(f(m)) for f in actions] for m in cl.pc.label_maps()[:8]]
 @lru_cache(None)
 def ex(s,m):return B.exterior(m,cl.pc.label_maps()[s])
 @lru_cache(None)
 def sp(s,u):return cl.pc.spinlift(cl.pc.label_maps()[s],u)
 @lru_cache(None)
 def cov(s,e):
  a,b,i=e//(16*n),e//16%n,e%16
  X,Y,Z=tables[s];r=defaultdict(F)
  for j,c in X[a].items():r[packA(j,b,i,n)]+=c
  for j,c in Y[b].items():r[packA(a,j,i,n)]+=c
  for j,c in Z[i].items():r[packA(a,b,j,n)]+=c
  return B.clean(r)
 def op(s,x):
  o=defaultdict(F)
  for (r,u,m,e),v in x.items():
   for j,c in sp(s,u).items():o[r,j,m,e]+=v*c
   for j,c in ex(s,m).items():o[r,u,j,e]+=v*c
   for j,c in cov(s,e).items():o[r,u,m,j]+=v*c
  return B.clean(o)
 return op

def dj(x,j,radical):
 o=defaultdict(F)
 for (r,u,m,e),v in x.items():
  if radical:
   if j in m:continue
   mm=(j,)+m
   o[r+1,u,tuple(sorted(mm)),e]+=v*cl.pc.sign(mm)*(-1)**u.bit_count()
  else:
   for t,c in cl.pc.g(j,u).items():o[r,t,m,e]+=v*c
 return B.clean(o)
def pair_projection(x,n):
 y=[defaultdict(F),defaultdict(F)]
 for (r,u,m,e),v in x.items():
  a,b,i=e//(16*n),e//16%n,e%16
  for k,c in O.bylabel[a,i].items():y[int(k>=16)][r,u,m,b,k]+=v*c
 return [B.clean(z) for z in y]

def prove_parameter(name,O0,O1,rep,n):
 delta0=d0(O0)
 if delta0:S.note(name,'d0(O0) diagnostic',len(delta0),list(delta0.items())[:3])
 assert not delta0
 act=act_tensor([X.Vact,rep,U],n)
 va=C.labels({k:v for k,v in O0.items() if k[0]==0},8,act)
 vr=C.labels({k:v for k,v in O0.items() if k[0]==1},0,act)
 ka=-2*h[8]
 g=lin([F(1,ka),F(1,ka)],[dj(va[8],7,False),dj(va[7],8,False)])
 assert all(not act(s,g) for s in range(8))
 fail={}
 for i in range(32):
  target=vr[i] if i<16 else va[i-16]
  diff=lin([1,-1],[dj(g,i if i<16 else i-16,i<16),target])
  for ty,z in zip((16,128),pair_projection(diff,n)):
   if z:
    k=min(z);fail.setdefault(ty,[]).append({'lambda_label':i,'coordinate':k,'value':str(z[k]),'support':len(z)})
 row={'input':name,'actual_O_s_support':[len(O0),len(O1)],
   'ghost_zero_candidate':len(g),'ghost_zero_candidate_sha256':A.digest(g),
   'all_32_lambda_coefficients_checked':True,'failure_by_type_fixed_H_and_G':fail,
   'ghost_zero_primitive_unique_by_opposite_active_clifford':True}
 if fail:return {**row,'passes':False}
 je=lin([1,-1],[O1,D(g)])
 assert d0(g)==O0 and lin([1,-1,-1],[O1,D(g),je])=={}
 return {**row,'passes':True,'J_e_support':len(je),'J_e_sha256':A.digest(je),
    'companion_field_identity':'dO=Od and regular exact coefficient division by delta',
    'genuine_pullback_parameter_for_this_input':'pi(-Tlift+dJlift+Jlift d_L)=fK, arbitrary ambient field'}

def switch(name,exe,cache):
 def value(k,f):
  if k not in cache:cache[k]=f(exe)
  return cache[k]
 def transport(x,act,n):return E.action(exe,1,x,act,n)
 if name=='vector_spinor':
  Hv=value('Hvs',Hvs);Gv=value('Gvs',Gvs)
  HH=value('Hss',Hss);gv0,gv1=value('Gvector',X.Gv)
  old=A.read('spinor_input_homotopies',TR)
  Bcols=defaultdict(list)
  for i,rr in enumerate(old['B_i_matrix_sparse']):
   for b,s,c in rr:Bcols[b].append((s,15-i,-h[i]*F(c)))
  def gq(x):
   y=defaultdict(F)
   for (r,u,m,e),c in x.items():
    a,b=divmod(e,9)
    for s,j,v in Bcols[b]:y[r,u,m,packA(a,s,j,16)]+=c*v
   return B.clean(y)
  fld,_=Rel.arrays(F(1152));Hmap=defaultdict(list)
  for a,M in enumerate(fld):
   for (i,j,n),v in M.items():
    if Rel.PS(0)<=i<=Rel.PS(15) and Rel.PV(0)<=j<=Rel.PV(15):
     assert n==0;w=i-Rel.PS(0);Hmap[15-w].append((a,j-Rel.PV(0),-v*h[w]))
  y=defaultdict(F)
  for (r,u,m,e),c in HH.items():
   k,i=divmod(e,16)
   for a,s,v in Hmap[k]:y[r,u,m,packA(a,s,i,16)]+=c*v
  ψ=lambda rad:tensor(psv(rad),rad)
  pv,ps,link,scale,inv=P.bind(exe)
  pv={(r,u,m,inv[e]):c/scale[inv[e]] for (r,u,m,e),c in pv.items()}
  z=P.T.S.Z
  ret=defaultdict(F)
  for (r,u,m,b),c in z.items():
   for s,i,t in Bcols[b]:ret[r,u,m,16*s+i]-=t*c
  A0=d0(Hv);A1=lin([1,1],[W.R(pv,False),B.clean(ret)])
  B0=d0(Gv)
  N0=transport(pv,psv,False)
  fL=defaultdict(F)
  for (r,u,m,e),v in ps.items():
   for a,s,c0 in Hmap[e]:fL[r,u,m,16*a+s]-=v*c0
  B1=lin([1,-1],[N0,B.clean(fL)])
  S.note('vector_spinor input homotopy checks',len(lin([1,-1],[A0,A1])),len(lin([1,-1],[B0,B1])))
  assert A0==A1
  assert B0==B1
  O0=lin([1,1,1,1],[transport(Hv,ψ,False),W.R(Gv,False),gq(gv0),B.clean(y)])
  O1=lin([1,1,1],[transport(Hv,ψ,True),W.R(Gv,True),gq(gv1)])
  return prove_parameter(name,O0,O1,psv,16)
 if name=='scalar_spinor':
  HH=value('Hss',Hss);GG=value('Gss',C.low_chiG)
  b0,b1=value('Gs',C.low_vG)
  def gq(x):
   return {(r,u,m,packA(a,15-i,i,16)):-h[i]*v for (r,u,m,a),v in x.items() for i in range(16)}
  ψ=lambda rad:tensor(rad,rad)
  O0=lin([1,1,1],[transport(HH,ψ,False),W.R(GG,False),gq(b0)])
  O1=lin([1,1,1],[transport(HH,ψ,True),W.R(GG,True),gq(b1)])
  return prove_parameter(name,O0,O1,U,16)
 assert name=='36'
 HH=value('H36',X.Hw);GG=value('G36',G36)
 gss=value('Gss',C.low_chiG)
 h0=value('Hv0',C.low_vH);h1=value('Hv1',C.higher_vH)
 cc,_,_=W.gamma_return()
 GS=defaultdict(list)
 for i,row in enumerate(cc):
  for (w,j),v in row.items():GS[15-j].append((w,15-i,-v*h[i]*h[j]))
 y=defaultdict(F)
 for (r,u,m,e),v in gss.items():
  a,j=divmod(e,16)
  for w,i,c in GS[j]:y[r,u,m,packA(a,w,i,81)]+=c*v
 Gmetric,gg=C.M.Q.A.Q.metric()
 def hl(x):
  o=defaultdict(F)
  for (r,u,m,e),v in x.items():
   c,i=divmod(e,16)
   for g,b0 in gg.items():
    a,b=divmod(g,9)
    o[r,u,m,packA(a,9*b+c,i,81)]+=64*b0*v
    o[r,u,m,packA(a,9*c+b,i,81)]-=64*b0*v
  return B.clean(o)
 VV=lambda rad:tensor(X.Vact(rad),X.Vact(rad))
 ψ=lambda rad:tensor(VV(rad),rad)
 O0=lin([1,1,1,1],[transport(HH,ψ,False),W.R(GG,False),B.clean(y),hl(h0)])
 O1=lin([1,1,1],[transport(HH,ψ,True),W.R(GG,True),hl(h1)])
 return prove_parameter(name,O0,O1,VV,81)

def solve(exe,vsha,checkpoint):
 v=A.read('ambient_mixed_vector_input',vsha)
 assert v['passes']
 assert A.read('ambient_mixed_scalar_input',X.SCALAR)['parameter_pass']
 assert C.formal()
 out=[];cache={}
 for tag in ORDER:
  row=switch(tag,exe,cache)
  S.note(tag,row['actual_O_s_support'],row['passes'])
  out.append(row)
  if checkpoint:checkpoint.write_text(json.dumps(out,indent=2)+'\n')
  if not row['passes']:break
 return {'schema':'p05-full32-cartan-ambient-mixed-length-one-v1','vector_input_receipt_sha256':vsha,
  'relative_algebra_sha256':C.REL,'graded_sign_identity_checked':True,
  'results':out,'scope':'New source coverage only. A failed coefficient excludes the saved first homotopies only.'}

def main():
 p=argparse.ArgumentParser();p.add_argument('vector_sha256');p.add_argument('--checkpoint',type=Path);a=p.parse_args()
 with TemporaryDirectory(prefix='p05-ambient-mixed-length-one-') as td:
  exe=str(Path(td)/'kernel');src=Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')
  cc=shutil.which('c++') or shutil.which('clang++');assert cc
  subprocess.run([cc,'-O3','-std=c++17',str(src),'-o',exe],check=True)
  print(json.dumps(solve(exe,a.vector_sha256,a.checkpoint),indent=2))
if __name__=='__main__':main()
