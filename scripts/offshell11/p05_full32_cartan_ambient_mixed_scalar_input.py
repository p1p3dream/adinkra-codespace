#!/usr/bin/env python3
"""Ambient mixed Lorentz/charge pair gate on the scalar field/parameter pair."""
import json,shutil,subprocess
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory
import p05_full32_cartan_regular_length_two_channels as M
import p05_full32_cartan_omega_trace_length_one as V
import p05_full32_cartan_missing_36_spinor_return as W
import p05_full32_cartan_missing_36_pair_coherence as R

E,T,S,A,B,L,N,cl,PT=M.E,M.T,M.S,M.A,M.B,M.L,M.N,M.cl,M.PT
P=T.P;O=P.O
lin=L.lin;d0=E.d0;D=E.D
REL='e2f49d2ed2b34b2aeb6e4fba758bbbddd70d9cc693097b337529348003d15b2e'
REG='1d84cc5dd1e7aba66055271780cab8dee28416d8300f1faac12b79d64a2dca9a'
PARN='245e7539b9a8ea182a3f15ba98f275d7b5701534996adde66c9e050ff14ecc7f'
SC='a19e2591be64172c92819dce09eb472663d7ed1e4be0408d07230d69caead2a0'
BETA='4f938531cee6a2cb7bca000548d2021146c2c61c5fbe0260c0c2cdb8c0f6eb48'
TR='350d0b8027e7cc8a6b0dd10266ed17ad447fdcb9e3539dd51ab241fc64112001'
HI='8f59b002e2c73363060417aa1c5261c1f86a0b3cc3783231ff2df858eb3d7bd7'
maps=cl.pc.label_maps()[:8]
def rdot(x,normal):return W.R(x,normal)
def unpack(x):return {(r,u,m,a//16,a%16):c for (r,u,m,a),c in x.items()}
def pack(x):return {(r,u,m,16*a+i):c for (r,u,m,a,i),c in x.items()}

def low_vG(exe):
 old=A.read('regular_length_two_channels',REG)
 d=next(x for x in old['results'] if x['projection']=='scalar_to_vector')
 assert d['passes'] and d['kappa']=='1152' and not d['full_first_primitive_freedom_dimension']
 ws,act,_=T.representation(9)
 X,p0=M.source(exe,9,0,ws,act)
 Y,p1=M.source(exe,9,2,ws,act)
 assert [p0,p1]==d['ghost_one_profiles']
 b0=lin(map(F,d['b0_initial_coefficients']),X)
 b1=lin(map(F,d['b0_freedom_b1_and_kappa_coefficients'][:len(Y)]),Y)
 assert [A.digest(v) for v in (b0,b1)]==d['b_sha256']
 return b0,b1

def a_cleanup(exe):
 old=A.read('scalar_partner_second_radical',BETA)['spinor_length_one']
 X,profile=S.panel(1,0,0,S.W,S.groups(B.compact_lie(),lambda rad:rad),1,exe,spinor=True)
 a=lin(map(F,old['cleanup_coefficients']),X)
 assert A.digest(a)==old['a_sha256']
 A.read('scalar_spinor_charge_gate',SC)
 return a

def low_vH(exe):
 Z=[v for r in range(2) for v in V.T.basis(1,r,exe)]
 t=A.read('omega_trace_length_one',TR)
 f=A.read('omega_traceless_full_trait',HI)
 a=V.trace(lin(map(F,t['first_cleanup_coefficients_before_trace_projection']),Z))
 c=V.T.high(lin(map(F,f['c0_coefficients']),Z))
 return V.T.raw(lin([1,1],[a,c]))

def higher_vH(exe):
 f=A.read('omega_traceless_full_trait',HI)
 Z=[v for r in range(2) for v in V.T.basis(3,r,exe)]
 return V.T.raw(V.T.high(lin(map(F,f['c1_coefficients']),Z)))

def low_chiG(exe):
 old=A.read('enlarged_null_parameter_spinors',PARN)
 out=defaultdict(F)
 for row in old['screens']:
  if row['input']!='scalar_spinor':continue
  lo,hi=(0,16) if row['type']==16 else (16,144)
  X=[];g=P.groups(lo,hi)
  for r,n in enumerate((4,1) if lo==0 else (8,2)):
   x,p=S.panel(1,r,1,O.wfull[lo:hi],g,n,exe,spinor=True)
   assert p==row['genuine_source_profiles'][r]
   X+=x
  c=lin(map(F,row['primitive_coefficients']),X)
  assert A.digest(c)==row['primitive_sha256']
  for (r,u,m,j),v in c.items():
   for (e,i),co in O.bases[lo+j].items():out[r,u,m,16*e+i]+=co*v
 return B.clean(out)

def make_act():
 vv=[N.dual({(i,j):c for j,a in enumerate(g) for i,c in a.items()}) for g in maps]
 @lru_cache(None)
 def spin(s,u):return cl.pc.spinlift(maps[s],u)
 @lru_cache(None)
 def ext(s,m):return B.exterior(m,maps[s])
 def act(s,x):
  y=defaultdict(F)
  for (r,u,m,a,i),c in x.items():
   for v,b in spin(s,u).items():y[r,v,m,a,i]+=b*c
   for n,b in ext(s,m).items():y[r,u,n,a,i]+=b*c
   for k,b in vv[s][a].items():y[r,u,m,k,i]+=b*c
   for j,b in maps[s][i].items():y[r,u,m,a,j]+=b*c
  return B.clean(y)
 return act
def labels(data,base,act):
 vals={base:data};bank=[base]
 for i in bank:
  for s,m in enumerate(maps):
   for j,c in m[i].items():
    if j not in vals:vals[j]=lin([1/F(c)],[act(s,vals[i])]);bank.append(j)
 assert len(vals)==16
 for i,x in vals.items():
  for s,m in enumerate(maps):
   assert act(s,x)==lin(m[i].values(),[vals[j] for j in m[i]])
 return vals
def Aact(x,j):
 y=defaultdict(F)
 for (r,u,m,a,i),v in x.items():
  for k,c in cl.pc.g(j,u).items():y[r,k,m,a,i]+=v*c
 return B.clean(y)
def Dact(x,j):
 y=defaultdict(F)
 for (r,u,m,a,i),v in x.items():
  if j not in m:
   n=(j,)+m
   y[r+1,u,tuple(sorted(n)),a,i]+=v*cl.pc.sign(n)*(-1)**u.bit_count()
 return B.clean(y)
def projection(x):
 r=[defaultdict(F),defaultdict(F)]
 for (k,u,m,a,i),v in x.items():
  for j,c in O.bylabel[a,i].items():r[int(j>=16)][k,u,m,j]+=c*v
 return [B.clean(a) for a in r]

def formal():
 # Noncommutative free algebra with d on compatible charge maps. The even
 # N discrepancy is dG+Gd; odd R discrepancy is dH-Hd.
 def p(*word):return {word:1}
 def mul(x,y):
  z=defaultdict(int)
  for aa,c in x.items():
   for bb,b in y.items():
    q=list(aa+bb);s=1
    again=True
    while again:
     again=False
     for i in range(len(q)-1):
      if q[i:i+2]==['d','d']:s=0;break
      if q[i]=='d' and q[i+1] in ('N','R','l','q'):
       s*=(-1 if q[i+1] in ('R','q') else 1)
       q[i:i+2]=[q[i+1],'d'];again=True;break
    z[tuple(q)]+=s*c*b
  return B.clean(z)
 def f(*xs):
  d=defaultdict(int)
  for c,x in xs:
   for k,v in x.items():d[k]+=c*v
  return B.clean(d)
 d,n,r,l,q,G,H=[p(x) for x in ('d','N','R','l','q','G','H')]
 U=f((1,mul(d,G)),(1,mul(G,d)))
 V=f((1,mul(d,H)),(-1,mul(H,d)))
 T=f((1,mul(n,H)),(1,mul(r,G)),(1,mul(G,q)),(-1,mul(H,l)))
 diff=f((1,mul(n,V)),(-1,mul(r,U)),(1,mul(U,q)),(-1,mul(V,l)))
 assert diff==f((1,mul(d,T)),(-1,mul(T,d)))
 return True

def solve(exe):
 rel=A.read('simultaneous_relative_lorentz',REL)
 assert not rel['mixed_residual']
 assert formal()
 # Bind the saved K on the scalar input. The homotopy is field -> parameter;
 # there is no K term on its parameter defect O(s).
 kcols=[(row['pair'],[(i,j,n,c) for (i,j,n),c in row['entries'] if j==9])
        for row in rel['mixed_relative_homotopies']]
 assert any(vals for a,vals in kcols)
 b0,b1=low_vG(exe);aa=a_cleanup(exe);gchi=low_chiG(exe);hv=low_vH(exe)
 n0=E.action(exe,1,aa,lambda r:r,False)
 assert not lin([1,1],[n0,rdot(b0,False)])
 n1=E.action(exe,1,aa,lambda r:r,True)
 F1=lin([1,1,1,-1,-1152],[n1,rdot(b0,True),rdot(b1,False),gchi,hv])
 S.note('mixed scalar O1 support',len(F1),'d0',len(d0(F1)))
 assert not d0(F1)
 assert all(len(m)==15+r for r,u,m,e in F1)
 act=make_act()
 active=labels(unpack({k:v for k,v in F1.items() if k[0]==0}),8,act)
 radical=labels(unpack({k:v for k,v in F1.items() if k[0]==1}),0,act)
 h=cl.pc.metric_signs()
 k0=-2*h[8]
 g=lin([F(1,k0),F(1,k0)],[Aact(active[8],7),Aact(active[7],8)])
 assert all(not act(i,g) for i in range(8))
 failed={};counts={}
 for i in range(32):
  dst=radical[i] if i<16 else active[i-16]
  actual=Dact(g,i) if i<16 else Aact(g,i-16)
  d=lin([1,-1],[actual,dst])
  nested=projection(d)
  for ty,j in ((16,0),(128,1)):
   if nested[j]:
    k=min(nested[j]);failed.setdefault(ty,[]).append({'lambda_label':i,'coef_position':k,'coef':str(nested[j][k]),'support':len(nested[j])})
 sc={'schema':'p05-full32-cartan-ambient-mixed-scalar-input-v1',
  'relative_algebra_sha256':REL,'length_two_channels_sha256':REG,'null_parameter_sha256':PARN,
  'scalar_source_only':True,'mixed_pair_types':[16,128],
  'formal_graded_sign_identity_checked':True,'O_s_support_mod_delta_squared':[0,len(F1)],
  'O1_evaluation_sha256':A.digest(F1),'verified_order_one_parameter_defect_closed':True,
  'actual_K_nonzero_entries_on_scalar_field':sum(len(vals) for _,vals in kcols),
  'no_order_zero_primitive_freedom':'negative radical count for g0',
  'all_32_lambda_coefficients_checked':True,
  'ghost_zero_candidate_support':len(g),'ghost_zero_candidate_sha256':A.digest(g),
  'failure_by_type_fixed_H_and_G':failed}
 if not failed:
  higher=higher_vH(exe)
  F2=lin([1,-1152],[rdot(b1,True),higher])
  je=lin([1,-1],[F2,D(pack(g))])
  assert lin([1,-1],[d0(pack(g)),F1])=={}
  assert lin([1,-1,-1],[F2,D(pack(g)),je])=={}
  sc.update(parameter_pass=True,field_pass_by_regular_division=True,J_e_support=len(je),
      J_e_sha256=A.digest(je),F2_sha256=A.digest(F2),
      scope='Both pair types on the scalar input only; companion field identity by dO=Od and torsion-free cancellation. No other input or global pullback coherence claimed.')
 else:
  sc.update(parameter_pass=False,scope='Fixed first homotopies, scalar input only. Failure does not quantify over changes of the saved first homotopies.')
 return sc

def main():
 with TemporaryDirectory(prefix='p05-ambient-mixed-scalar-') as td:
  exe=str(Path(td)/'kernel');cpp=Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')
  cc=shutil.which('c++') or shutil.which('clang++');assert cc
  subprocess.run([cc,'-O3','-std=c++17',str(cpp),'-o',exe],check=True)
  print(json.dumps(solve(exe),indent=2))
if __name__=='__main__':main()
