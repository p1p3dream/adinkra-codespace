#!/usr/bin/env python3
"""Second homotopy on the new spinor slots of the scalar attachment."""
import json,shutil,subprocess
from tempfile import TemporaryDirectory
from pathlib import Path
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
import p05_full32_cartan_scalar_spinor_charge_gate as G

T,S,Q,A,B,cl=G.T,G.S,G.Q,G.A,G.B,G.cl
lin=S.lin
GATE='a19e2591be64172c92819dce09eb472663d7ed1e4be0408d07230d69caead2a0'
h=S.h
maps=cl.pc.label_maps()[:8]

def lift_b(exe,gs):
 old=A.read('scalar_spinor_charge_gate',GATE)
 prev=A.read('scalar_partner_second_radical',T.PREV)
 rec=A.read('scalar_second_radical_trait',G.ANTI)
 bp=[]
 projs,ev=S.projectors(gs)
 for ty in (36,84):
  ws,act,down,up=S.reduced_spectator(ty,projs,with_lift=True)
  gr=S.groups(gs,act)
  cols=[]
  v=rec['projections'][str(ty)]
  for r,k in enumerate(S.dims(1,1,ty)):
   C,p=S.panel(1,r,1,ws,gr,k,exe)
   cols+=C
  b=lin(map(F,v['b_coefficients']),[cols[j] for j in v['b_source_columns']])
  assert A.digest(b)==v['b_sha256']
  bp.append(up(b))
 cols,pr=S.panel(1,0,0,S.W,S.groups(gs,lambda z:z),1,exe,spinor=True)
 ra=prev['spinor_length_one']
 a=lin(map(F,ra['cleanup_coefficients']),cols)
 assert A.digest(a)==ra['a_sha256']
 bs=lin([-1],[G.symmetric(a,True)])
 assert A.digest(bs)==old['symmetric_b_sha256']
 b=defaultdict(F)
 for a0 in bp:
  for (r,u,m,e),v in a0.items():
   i,j=S.pairs[e]; b[r,u,m,i,j]+=v;b[r,u,m,j,i]-=v
 for (r,u,m,e),v in bs.items():
  i,j=divmod(e,16)
  b[r,u,m,i,j]+=v
  if i!=j:b[r,u,m,j,i]+=v
 return a,B.clean(b)

def coeff(a,b,normal):
 out=defaultdict(F)
 if not normal:
  for (r,u,m,i),c in a.items():
   for j in range(16):
    k=15-j
    out[r,u,m,i,j,k]-=h[j]*c
    out[r,u,m,j,i,k]-=h[j]*c
 for (r,u,m,j,k),c in b.items():
  s=(-1)**u.bit_count()
  if normal:
   rows=((i,m[:l]+m[l+1:],s*(-1)**l) for l,i in enumerate(m))
  else:
   rows=((15-i,tuple(sorted((i,)+m)),s*h[i]*cl.pc.sign((i,)+m))
         for i in range(16) if i not in m)
  for i,n,v in rows:
   out[r,u,n,i,j,k]-=v*c
   out[r,u,n,j,i,k]-=v*c
 return B.clean(out)

def active(x,j):
 z=defaultdict(F)
 for (r,u,m,*e),c in x.items():
  for v,b in cl.pc.g(j,u).items():z[r,v,m,*e]+=b*c
 return B.clean(z)

@lru_cache(None)
def Aspin(s,u):return cl.pc.spinlift(maps[s],u)
@lru_cache(None)
def Ext(s,m):return B.exterior(m,maps[s])

def act(s,x):
 out=defaultdict(F);M=maps[s]
 for (r,u,m,i,j,k),c in x.items():
  for v,b in Aspin(s,u).items():out[r,v,m,i,j,k]+=b*c
  for n,b in Ext(s,m).items():out[r,u,n,i,j,k]+=b*c
  for v,b in M[i].items():out[r,u,m,v,j,k]+=b*c
  for v,b in M[j].items():out[r,u,m,i,v,k]+=b*c
  for v,b in M[k].items():out[r,u,m,i,j,v]+=b*c
 return B.clean(out)

# Preserve the all-input tensor, including exchange-related pairs.
def coefficients_at_active_labels(v):
 vals={8:v};work=[8];path=[]
 for i in work:
  for s,m in enumerate(maps):
   for j,c in m[i].items():
    if j not in vals:
     vals[j]=lin([1/F(c)],[act(s,vals[i])])
     path.append((i,j,s,int(c)));work.append(j)
 assert len(vals)==16
 for i,v in vals.items():
  for s,m in enumerate(maps):
   assert act(s,v)==lin(m[i].values(),[vals[j] for j in m[i]])
 return vals,path

def solve(exe):
 a,b=lift_b(exe,B.compact_lie())
 o0,o1=coeff(a,b,False),coeff(a,b,True)
 assert all(r==0 and len(m)==16 for (r,u,m,i,j,k) in o0)
 S.note('spinor parameter defect support',len(o0),len(o1))
 vals,path=coefficients_at_active_labels(o0)
 # Active Cartan lambdas are independent in ghost one, with no linear relations.
 ka=-2*h[8]
 g=lin([1/F(ka),1/F(ka)],[active(vals[8],7),active(vals[7],8)])
 for j in range(16):
  assert active(g,j)==vals[j],('ghost-zero primitive fails',j)
 for s in range(8):
  assert not act(s,g)
 # J(e_k)=D J(s_k)-O(s_k)_1, with the d0 part cancelled exactly.
 # D on a ghost-zero r=0 cochain applies the pinned normal contraction.
 zg={}
 if g:
  for (r,u,m,i,j,k),c in g.items():zg[r,u,m,(16*i+j)*16+k]=c
 Dg=S.dN(zg)
 Dg={(r,u,m,e//256,e//16%16,e%16):c for (r,u,m,e),c in Dg.items()}
 je=lin([1,-1],[Dg,o1])
 assert G.poly((0,1,o0),(0,-1,active(g,8)),(1,1,o1),(1,-1,Dg),(1,1,je))==[]
 # This holds as cochains; closedness dO+Od follows from sealed H and K.
 # Torsion-free cancellation yields d J(e_k)=O(e_k) without an extra fit.
 # The literal full symmetric tensor covers all three charge channels at once.
 trace=defaultdict(F)
 for (r,u,m,i,j,k),c in g.items():
  if j==15-i:trace[r,u,m,k]+=h[i]*c
 assert not B.clean(trace)
 return {'schema':'p05-full32-cartan-scalar-spinor-pair-coherence-v1',
  'charge_gate_sha256':GATE,'sealed_antisymmetric_sha256':G.ANTI,
  'symmetric_components':[1,9,126],'all_spinor_inputs':16,
  'ordered_contraction_K':-30,'active_opposite_pair':[8,7],
  'active_opposite_bracket':ka,'active_label_recovery':path,
  'actual_O_s_support':[len(o0),len(o1)],
  'ghost_zero_J_s_support':len(g),'ghost_zero_J_s_sha256':A.digest(g),
  'ghost_zero_J_s_all_16_coefficients_verified':True,'J_s_scalar_trace_zero':True,
  'J_e_support':len(je),'J_e_sha256':A.digest(je),
  'parameter_identity_coefficients':[0,1],
  'field_identity':'dJ(e)=O(e) by the verified parameter identity, dO+Od=0 and torsion-free delta cancellation',
  'scope':'Pair coherence up to second homotopy for the new scalar/spinor presentation only.'}

def main():
 with TemporaryDirectory(prefix='p05-scalar-spinor-pair-') as tmp:
  exe=str(Path(tmp)/'kernel')
  src=Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')
  cc=shutil.which('c++') or shutil.which('clang++');assert cc
  subprocess.run([cc,'-O3','-std=c++17',str(src),'-o',exe],check=True)
  print(json.dumps(solve(exe),indent=2))

if __name__=='__main__':main()
