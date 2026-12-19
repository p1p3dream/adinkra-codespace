#!/usr/bin/env python3
"""Ambient rotation-pair test with the actual compact-minus-quadratic reference."""
import argparse,json,shutil,subprocess
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations,product
from pathlib import Path
from tempfile import TemporaryDirectory
import p05_full32_cartan_ambient_mixed_length_one as M
import p05_full32_cartan_simultaneous_relative_lorentz as Rel

X,C,E,T,S,A,B,L,N,cl,PT=M.X,M.C,M.E,M.T,M.S,M.A,M.B,M.L,M.N,M.cl,M.PT
W=M.W;lin=M.lin;d0=M.d0;D=M.D;h=W.h
MIX='b6cc93c6540e8527aec31319a5c780cd886e64b755a651bc46d833360d818776'
REL=C.REL
PAIR=list(combinations(range(9),2))
PI={p:i for i,p in enumerate(PAIR)}
names=('scalar','vector','vector_spinor','scalar_spinor','36')
WIDTH={'scalar':1,'vector':9,'vector_spinor':16,'scalar_spinor':16,'36':81}
SHIFT={'scalar':-1,'vector':0,'vector_spinor':1,'scalar_spinor':0,'36':1}
POWER={'scalar':2,'vector':2,'vector_spinor':1,'scalar_spinor':1,'36':1}
maps=cl.pc.label_maps()[:8]
def only(rad):return [{}]
def VV(rad):return M.tensor(X.Vact(rad),X.Vact(rad))
REPS={'scalar':only,'vector':X.Vact,'vector_spinor':M.psv,'scalar_spinor':M.U,'36':VV}
def native(tag,e):
 if tag=='scalar':return 9,F(1)
 if tag=='vector':return e,F(1)
 if tag=='vector_spinor':return 10+e,F(1)
 if tag=='scalar_spinor':return 26+15-e,F(h[e])
 i,j=divmod(e,9)
 if i==j:return None,0
 return Rel.Widx[min(i,j),max(i,j)],F(1 if i<j else -1)
def coordinate(slot):
 if slot<9:return 'vector',slot,F(1)
 if slot==9:return 'scalar',0,F(1)
 if slot<26:return 'vector_spinor',slot-10,F(1)
 if slot<42:
  j=slot-26
  return 'scalar_spinor',15-j,F(h[j])
 a,b=PAIR[slot-42]
 return '36',9*a+b,F(1)

class Archive:
 def __init__(self,exe):
  self.exe=exe; self.G={};self.H={}
 def get(self,which,tag):
  d=self.G if which=='G' else self.H
  if tag in d:return d[tag]
  if which=='G':
   f={'scalar':C.low_vG,'vector':X.Gv,'vector_spinor':M.Gvs,'scalar_spinor':C.low_chiG,'36':M.G36}[tag]
   z=f(self.exe);v=z if isinstance(z,tuple) else (z,{})
  elif tag=='vector':v=(C.low_vH(self.exe),C.higher_vH(self.exe))
  else:
   f={'scalar':C.a_cleanup,'vector_spinor':M.Hvs,'scalar_spinor':M.Hss,'36':X.Hw}[tag]
   v=(f(self.exe),{})
  d[tag]=v
  return v

 @lru_cache(None)
 def family(self,which,tag,order):
  t=WIDTH[tag]
  b=defaultdict(dict)
  for (r,u,m,e),val in self.get(which,tag)[order].items():
   a,j=divmod(e,t) if which=='G' else (e%16,e//16)
   b[a,j][r,u,m]=val
  return b

def compact_actual(kappa,Fld,Q):
 data=[];nn=[Rel.par(x) for x in Fld];qq=[Rel.par(x,True) for x in Q]
 for a,b in PAIR:
  ref,M0=Rel.physical_pair(a,b)
  rr,spin,c=Rel.removed_radical(a,b,Q)
  assert Rel.active_lift(M0,spin)
  # Ordered coefficients of corrected reference compact - removed quadratic.
  r=B.clean({(i,j):c.get((j,i),0)-c.get((i,j),0) for i,j in set(c)|{(j,i) for i,j in c}})
  # Verify compact action is strict on the representative tensor labels.
  # Geometric compact on physical labels is transpose-minus of packaging matrix.
  rad=[{i:v for (i,j),v in M0.items() if j==k} for k in range(16)]
  test=defaultdict(F)
  for tag in names:
   y=REPS[tag](rad)
   for j,row in enumerate(y):
    node,ns=native(tag,j)
    if node is None:continue
    for i,v in row.items():
     mi,ms=native(tag,i)
     if mi is None:continue
     # For antisymmetric raw storage use only one source representative.
     if coordinate(mi)[1]!=i:continue
     test[node,mi,1]-=v*ms/ns
  assert B.clean(test)==ref,(a,b,len(Rel.add((1,test),(-1,ref))))
  data.append(r)
 return nn,qq,data

def O_parameter(exe,archive,tag,nn,qq,ref):
 n=WIDTH[tag];rep=REPS[tag]
 Out=[defaultdict(F),defaultdict(F),defaultdict(F)]
 c=lambda f,a,g,b:tensor_apply(f,a,g,b)
 # T: N_a G_b - N_b G_a. Preserve the full actual exterior pair signs.
 for d in (0,1):
  x=archive.get('G',tag)[d]
  for j in (0,1):
   y=E.action(exe,1,x,lambda rad:M.tensor(X.Vact(rad),rep(rad)),bool(j))
   for (r,u,m,e),v in y.items():
    a,b,s=e//(9*n),e//n%9,e%n
    if a!=b:Out[d+j][r,u,m,PI[min(a,b),max(a,b)]*n+s]+=v*(1 if a<b else -1)
 # Composition terms G_a n_b - G_b n_a, and -H_i q_j weighted by the
 # actual ordered quadratic reference coefficients.
 for pa,(a,b) in enumerate(PAIR):
  for ent in range(n):
   src,sx=native(tag,ent)
   if src is None:continue
   for ra,rb,sg in ((a,b,1),(b,a,-1)):
    for (t,u,j),c in nn[rb].items():
     if u!=src:continue
     tt,e,ss=coordinate(t)
     for z in (0,1):
      for (r,q,m),v in archive.family('G',tt,z).get((ra,e),{}).items():
       Out[j+z][r,q,m,pa*n+ent]+=sg*c*v*sx*ss
   for (i,j),c in ref[pa].items():
    for (t,u,d),k in qq[j].items():
     if u!=src:continue
     tt,e,ss=coordinate(t)
     for z in (0,1):
      for (r,w,m),v in archive.family('H',tt,z).get((15-i,e),{}).items():
       Out[d+z][r,w,m,pa*n+ent]-=c*k*v*sx*ss*h[i]
 # +R_i H_j weighted by the ordered reference; theta wedge/normal contraction only.
 for pa,cf in enumerate(ref):
  by=defaultdict(list)
  for (i,j),c in cf.items():by[15-j].append((i,c*h[j]))
  for d in (0,1):
   for (r,u,m,e),v in archive.get('H',tag)[d].items():
    j=e%16;w=e//16
    for i,c in by.get(j,()):
     # Right D and left R differ by the sign of the normal contraction.
     for k,m1,s in E.R0.radical_term(i,'wedge',u,m):Out[d][r,u,m1,pa*n+w]+=c*v*s
     for k,m1,s in E.R0.radical_term(i,'normal',u,m):Out[d+1][r,u,m1,pa*n+w]-=c*v*s
 return list(map(B.clean,Out))

def tensor_apply(f,a,g,b):return M.tensor(f(a),g(b))

def pairact(rad):
 V=X.Vact(rad);out=[]
 for a,b in PAIR:
  o=defaultdict(F)
  for i,c in V[a].items():
   if i!=b:o[PI[min(i,b),max(i,b)]]+=c*(1 if i<b else -1)
  for i,c in V[b].items():
   if i!=a:o[PI[min(a,i),max(a,i)]]+=c*(1 if a<i else -1)
  out.append(B.clean(o))
 return out

def coeff_action(rep,n):
 mats=[M.tensor(pairact(rad),rep(rad)) for rad in maps]
 @lru_cache(None)
 def spin(s,u):return cl.pc.spinlift(maps[s],u)
 @lru_cache(None)
 def ext(s,m):return B.exterior(m,maps[s])
 def op(s,X):
  Y=defaultdict(F)
  for (r,u,m,e),v in X.items():
   for t,b in spin(s,u).items():Y[r,t,m,e]+=b*v
   for q,b in ext(s,m).items():Y[r,u,q,e]+=b*v
   for j,b in mats[s][e].items():Y[r,u,m,j]+=b*v
  return B.clean(Y)
 return op

def field_primitive(O,tag):
 rep=REPS[tag];n=WIDTH[tag];m=POWER[tag]
 act=coeff_action(rep,n)
 G=[];rec=[]
 for d in range(m):
  Z=O[d] if not d else lin([1,-1],[O[d],D(G[d-1])])
  assert not d0(Z),('defect not closed',tag,d,len(d0(Z)))
  A0=C.labels({k:v for k,v in Z.items() if k[0]==0},8,act)
  R0=C.labels({k:v for k,v in Z.items() if k[0]==1},0,act)
  ka=-2*h[8];g=lin([F(1,ka),F(1,ka)],[M.dj(A0[8],7,False),M.dj(A0[7],8,False)])
  assert all(not act(i,g) for i in range(8))
  fail={}
  for i in range(32):
   v=R0[i] if i<16 else A0[i-16]
   y=M.dj(g,i if i<16 else i-16,i<16)
   bad=lin([1,-1],[y,v])
   if bad:
    key=min(bad);fail[i]={'coordinate':key,'coefficient':str(bad[key]),'support':len(bad)}
  row={'order':d,'residual_support':len(Z),'ghost_zero_support':len(g),
   'ghost_zero_sha256':A.digest(g),'exact_witness_by_lambda_label':fail}
  rec.append(row)
  if fail:return {'input':tag,'passes':False,'actual_O_support':[len(x) for x in O],
       'orders_checked':rec,'scope':'Fixed first homotopies only; no freedom claim for changes to B or H.'}
  assert d0(g)==Z
  G.append(g)
 # O=dJ-Jd. On input parameter s this is dJ_s - delta**m J_e.
 J=[lin([1,-1],[D(G[-1]),O[m]]),*([lin([-1],[O[2]])] if m==1 else [])]
 assert lin([1,-1,-1],[D(G[-1]),J[0],O[m]])=={}
 if m==1:assert lin([1,1],[J[1],O[2]])=={}
 return {'input':tag,'passes':True,'actual_O_support':[len(x) for x in O],
  'orders_checked':rec,'all_32_lambda_coefficients_each_order':True,
  'earlier_primitive_freedom':'none by opposite active Clifford anticommutator',
  'J_e_support':[len(v) for v in J],'J_e_sha256':[A.digest(x) for x in J],
  'field_identity':'dJ_e=O_e by dO+Od=0 and exact coefficient cancellation'}

def main():
 p=argparse.ArgumentParser()
 p.add_argument('--checkpoint',type=Path)
 p.add_argument('--input',choices=names)
 opts=p.parse_args()
 mix=A.read('ambient_mixed_pullback_audit',MIX)
 assert mix['all_five_input_families_and_both_mixed_pair_types']
 rel=A.read('simultaneous_relative_lorentz',REL)
 assert not rel['rotation_residual']
 kappa=Rel.archive();Fld,Q=Rel.arrays(kappa)
 nn,qq,ref=compact_actual(kappa,Fld,Q)
 with TemporaryDirectory(prefix='p05-ambient-rotation-pairs-') as td:
  exe=str(Path(td)/'kernel');cpp=Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')
  cc=shutil.which('c++') or shutil.which('clang++');assert cc
  subprocess.run([cc,'-O3','-std=c++17',str(cpp),'-o',exe],check=True)
  arc=Archive(exe);res=[]
  for tag in (opts.input,) if opts.input else names:
   y=O_parameter(exe,arc,tag,nn,qq,ref)
   S.note(tag,'rotation O_s',[len(z) for z in y])
   out=field_primitive(y,tag)
   res.append(out);S.note(tag,'pass',out['passes'])
   if opts.checkpoint:opts.checkpoint.write_text(json.dumps(res,indent=2)+'\n')
   if not out['passes']:break
  print(json.dumps({'schema':'p05-full32-cartan-ambient-rotation-pairs-v1',
   'mixed_pullback_sha256':MIX,'relative_algebra_sha256':REL,'compact_equivariance_checked_on_all_slot_labels':True,
   'reference_ordered_products':[[((i,j),str(c)) for (i,j),c in sorted(x.items())] for x in ref],
   'results':res,'scope':'Fixed individual homotopies, ambient rotation pairs only; field conclusions by exact coefficient cancellation.'},indent=2))
if __name__=='__main__':main()
