#!/usr/bin/env python3
"""Fixed ambient mixed Lorentz/charge gate on the length-two vector input."""
import json,shutil,subprocess
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory
import p05_full32_cartan_ambient_mixed_scalar_input as C
import p05_full32_cartan_missing_36_relative_bracket as M36

M,E,T,S,A,B,L,N,cl,PT=C.M,C.E,C.T,C.S,C.A,C.B,C.L,C.N,C.cl,C.PT
P,O,W,R=C.P,C.O,C.W,C.R
lin=L.lin;d0=E.d0;D=E.D;maps=C.maps
VC='de38dbe90e9976d80794d63e7db4c66154ab0addf9fd75ca637d0c231896ebff'
SCALAR='d5a791098f5af93d3ccc6df1a561fcff3e9d430343e587fe5ff8c0b6d3a604ef'
def Vact(rad):return N.dual({(i,j):c for j,v in enumerate(rad) for i,c in v.items()})
def VUact(rad):
 return [{16*x+j:c for (x,j),c in row.items()}
         for row in O.matrix({(i,j):c for j,v in enumerate(rad) for i,c in v.items()}).values()]

def pack(x):
 return {(r,u,m,(9*a+b)*16+i):c for (r,u,m,a,b,i),c in x.items()}
def unpack(x):
 return {(r,u,m,e//144,(e//16)%9,e%16):c for (r,u,m,e),c in x.items()}

def reconstruct_first(exe,row,ty,ws,act):
 A,p=M.source(exe,ty,1,ws,act)
 B1,q=M.source(exe,ty,3,ws,act)
 assert [p,q]==row['ghost_one_profiles']
 b0=lin(map(F,row['b0_initial_coefficients']),A)
 n=len(B1)
 coeff=list(map(F,row['b0_freedom_b1_and_kappa_coefficients']))
 assert len(coeff)==n+row['full_first_primitive_freedom_dimension']
 F0=[lin(map(F,c),A) for c in row['first_primitive_freedom_in_basis']]
 B0=lin([1,*coeff[n:]],[b0,*F0]);b1=lin(coeff[:n],B1)
 assert [C.A.digest(x) for x in (B0,b1)]==row['b_sha256']
 return B0,b1

def Gv(exe):
 old=A.read('regular_length_two_channels',C.REG)
 scalar=next(x for x in old['results'] if x['projection']=='vector_to_scalar_raw_trace')
 sym=next(x for x in old['results'] if x['projection']=='vector_to_44')
 ws,act,d=T.representation(1)
 g0,g1=reconstruct_first(exe,scalar,1,ws,act)
 assert not g0
 G,I=C.M.Q.A.Q.metric()
 s1={(r,u,m,k):v*c/9 for (r,u,m,j),v in g1.items() for k,c in I.items()}
 ww,act,down,up=T.reduced(44,with_lift=True)
 b0,b1=reconstruct_first(exe,sym,44,ww,act);s0=up(b0);s1=lin([1,1],[s1,up(b1)])
 hist=A.read('regular_vector_36_chains',VC)
 row=next(x for x in hist['chain_maps'] if x['map']=='vector_to_36')
 ww,act,down,up=T.reduced(36,with_lift=True)
 lon=E.K.Q.A.Q
 rr=A.read('null_lorentz_parameter_screen',E.K.Q.A.LOR_SHA)
 rr=next(x for x in rr['results'] if x['isotype']==36)
 X=[v for r in range(2) for v in lon.param_basis(r)]
 y=[down(lon.project(v,G,I)[2]) for v in X]
 a0=lin(map(F,rr['exact_primitive_coefficients']),y)
 Y,_=E.K.panel(exe,1,3,ww,S.groups(N.gs,act))
 a1=lin(map(F,row['b1_coefficients']),[Y[j] for j in row['b1_source_columns']])
 assert [A.digest(v) for v in (a0,a1)]==row['b_sha256']
 return lin([1,1],[s0,up(a0)]),lin([1,1],[s1,up(a1)])

def Gchi_v(exe):
 old=A.read('enlarged_null_parameter_spinors',C.PARN)
 out=defaultdict(F)
 for row in old['screens']:
  if row['input']!='vector_spinor':continue
  lo,hi=(0,16) if row['type']==16 else (16,144)
  X=[];g=P.groups(lo,hi)
  for r,n in enumerate((9,4) if lo==0 else (17,8)):
   x,p=S.panel(1,r,2,O.wfull[lo:hi],g,n,exe,spinor=True)
   assert p==row['genuine_source_profiles'][r]
   X+=x
  c=lin(map(F,row['primitive_coefficients']),X)
  assert A.digest(c)==row['primitive_sha256']
  for (r,u,m,j),v in c.items():
   for (a,e),co in O.bases[lo+j].items():out[r,u,m,a,e]+=co*v
 ss,scale,inv=P.standard()
 assert all(v==1 for v in scale.values())
 z=defaultdict(F)
 for (r,u,m,a,e),v in out.items():
  for (b,i),w in O.bases[inv[e]].items():z[r,u,m,16*(9*a+b)+i]+=v*w
 return B.clean(z)

def Hw(exe):
 ww,act,down,up=T.reduced(36,with_lift=True)
 proj=W.spectral(B.compact_lie(),act)
 source=R.saved_r(exe,ww,act,proj)
 out={}
 for j in range(16):
  a={(r,u,m,e//16):v for (r,u,m,e),v in source.items() if e%16==j}
  for (r,u,m,e),v in up(a).items():out[r,u,m,16*e+j]=v
 return out

def scalar_target(a):
 G,I=C.M.Q.A.Q.metric()
 return {(r,u,m,16*e+i):c*v/9 for (r,u,m,i),v in a.items() for e,c in I.items() if c}

def act3():
 vv=[Vact(x) for x in maps]
 @lru_cache(None)
 def spin(s,u):return cl.pc.spinlift(maps[s],u)
 @lru_cache(None)
 def ext(s,m):return B.exterior(m,maps[s])
 def act(s,x):
  y=defaultdict(F);M=vv[s]
  for (r,u,m,a,b,i),c in x.items():
   for v,z in spin(s,u).items():y[r,v,m,a,b,i]+=c*z
   for n,z in ext(s,m).items():y[r,u,n,a,b,i]+=c*z
   for j,z in M[a].items():y[r,u,m,j,b,i]+=c*z
   for j,z in M[b].items():y[r,u,m,a,j,i]+=c*z
   for j,z in maps[s][i].items():y[r,u,m,a,b,j]+=c*z
  return B.clean(y)
 return act

def Aact(x,j):
 y=defaultdict(F)
 for (r,u,m,a,b,i),v in x.items():
  for k,c in cl.pc.g(j,u).items():y[r,k,m,a,b,i]+=v*c
 return B.clean(y)
def Dact(x,j):
 y=defaultdict(F)
 for (r,u,m,a,b,i),v in x.items():
  if j not in m:
   n=(j,)+m
   y[r+1,u,tuple(sorted(n)),a,b,i]+=v*cl.pc.sign(n)*(-1)**u.bit_count()
 return B.clean(y)
def projection(x):
 y=[defaultdict(F),defaultdict(F)]
 for (r,u,m,a,b,i),c in x.items():
  for j,v in O.bylabel[a,i].items():y[int(j>=16)][r,u,m,b,j]+=v*c
 return [B.clean(v) for v in y]

def ghost0(x,act,order):
 active=C.labels(unpack({k:v for k,v in x.items() if k[0]==0}),8,act)
 rad=C.labels(unpack({k:v for k,v in x.items() if k[0]==1}),0,act)
 ka=-2*cl.pc.metric_signs()[8]
 g=lin([F(1,ka),F(1,ka)],[Aact(active[8],7),Aact(active[7],8)])
 assert all(not act(i,g) for i in range(8))
 bad={}
 for i in range(32):
  y=rad[i] if i<16 else active[i-16]
  z=Dact(g,i) if i<16 else Aact(g,i-16)
  d=projection(lin([1,-1],[z,y]))
  for t,p in zip((16,128),d):
   if p:
    k=min(p);bad.setdefault(t,[]).append({'lambda_label':i,'coordinate':k,'value':str(p[k]),'support':len(p)})
 return pack(g),{'order':order,'actual_support':len(x),'primitive_support':len(g),
                  'primitive_sha256':A.digest(pack(g)),'all_32_lambda_coefficients_checked':True,
                  'failure_by_mixed_pair_type':bad}

def solve(exe,checkpoint):
 assert A.read('ambient_mixed_scalar_input',SCALAR)['parameter_pass']
 old=A.read('simultaneous_relative_lorentz',C.REL)
 assert not old['mixed_residual'] and C.formal()
 # Saved relative K is field-to-parameter, hence vanishes on s_v.
 count=sum(1 for row in old['mixed_relative_homotopies'] for ((i,j,n),v) in row['entries'] if j<9)
 assert count==0
 a=C.a_cleanup(exe);h0=C.low_vH(exe);b0,b1=Gv(exe)
 O0=lin([1,1,-1],[E.action(exe,1,h0,VUact,False),W.R(b0,False),scalar_target(a)])
 assert not d0(O0)
 act=act3()
 g0,first=ghost0(O0,act,0)
 result={'schema':'p05-full32-cartan-ambient-mixed-vector-input-v1',
   'relative_receipt_sha256':C.REL,'ambient_scalar_receipt_sha256':SCALAR,
   'source':'vector','fixed_first_homotopies':True,'relative_K_on_vector_field_entries':count,
   'order_zero':first}
 if checkpoint:checkpoint.write_text(json.dumps(result,indent=2)+'\n')
 if first['failure_by_mixed_pair_type']:
  return {**result,'passes':False,'scope':'Fixed first homotopies only, vector input, order-zero obstruction.'}
 h1=C.higher_vH(exe)
 chi=Gchi_v(exe)
 hw=Hw(exe)
 O1=lin([1,1,1,1,-1,-1],[E.action(exe,1,h0,VUact,True),E.action(exe,1,h1,VUact,False),
   W.R(b0,True),W.R(b1,False),chi,hw])
 X1=lin([1,-1],[O1,D(g0)])
 assert not d0(X1)
 g1,second=ghost0(X1,act,1)
 result.update(order_one=second,leading_primitive_unique_by_opposite_active_clifford=True)
 if second['failure_by_mixed_pair_type']:
  return {**result,'passes':False,'scope':'Fixed first homotopies only, vector input, order-one obstruction.'}
 O2=lin([1,1],[E.action(exe,1,h1,VUact,True),W.R(b1,True)])
 je=lin([1,-1],[O2,D(g1)])
 assert [d0(g0),lin([1,1],[D(g0),d0(g1)]),lin([1,1],[D(g1),je])]==[O0,O1,O2]
 result.update(passes=True,actual_O_s_support=[len(O0),len(O1),len(O2)],J_e_support=len(je),J_e_sha256=A.digest(je),
   companion_field_identity='exact from dO=Od, by coefficient cancellation of delta squared',
   scope='Both mixed pair types on vector only. Relative gauge parameter identity follows by projection of -Tlift+dJlift+Jlift d_L; no other input or rotation-pair claim.')
 return result

def main():
 import argparse
 p=argparse.ArgumentParser();p.add_argument('--checkpoint',type=Path);a=p.parse_args()
 with TemporaryDirectory(prefix='p05-ambient-mixed-vector-') as td:
  exe=str(Path(td)/'kernel');cpp=Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')
  cc=shutil.which('c++') or shutil.which('clang++');assert cc
  subprocess.run([cc,'-O3','-std=c++17',str(cpp),'-o',exe],check=True)
  print(json.dumps(solve(exe,a.checkpoint),indent=2))
if __name__=='__main__':main()
