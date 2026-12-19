#!/usr/bin/env python3
"""Literal null rotation of the 36 parameter, and the field symmetry check."""
import argparse,json,math,shutil,subprocess
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
import p05_full32_cartan_missing_36_spinor_return as W

K,T,S,Q,A,B,L,cl,P,N,PT=W.K,W.T,W.S,W.Q,W.A,W.B,W.L,W.cl,W.P,W.N,W.PT
C=W.C;lin=W.lin
TYPES=(9,84,231)
GATE='f1a618cfd9b5d17dd0d776555fa6daf4d2191d0c22e12bf26e2371793a44eae8'
REG='d9d1fdb4c2412f8a6175aa5174f551a024c9d9482063d0ecf4e8975b0ad723a7'
NULL='1fdca6d9ce7839cbb0f354e2923b1c77665fdfcbbe5420821e9802aa989d25b3'
ROT='84d2736dbfd4e3f4fd9474a0f5aae8f798376a73beb05c094d30c14c89246bf5'
OLDRETURN='95f9a6422d5c494fc4d976dd73f333d686f4815ccf62c298407e74bcb65d0d71'

def v_input(exe,ws,gs):
 x=W.read_beta()
 A2,_=K.panel(exe,2,3,ws,gs)
 co=x['count_three_source']['representatives_coordinates_in_ghost_two_basis']
 assert len(co)==1
 lam=F(x['coefficients'][x['selected_columns'].index(145)])
 v=lin([lam*F(z) for z in co[0]],A2)
 assert A.digest(v)==x['T_sha256'][0] and not T.Gd(v)
 return v

def rotate(x,a36):
 out=defaultdict(F);h=W.h
 for a,(word,T0) in enumerate(N.V):
  ss=N.mixed(PT,T0);g=defaultdict(F)
  for w,z in zip(ss,N.gs):
   for k,v in z.items():g[k]+=w*v
  cols=[{i:c for (i,j),c in g.items() if j==k and c} for k in range(16)]
  spin=[cl.pc.spinlift(cols,u) for u in range(256)]
  spec=a36(cols)
  @lru_cache(None)
  def ext(m):return tuple(B.exterior(m,cols).items())
  for (r,u,m,b),v in x.items():
   if r:
    for k,c in spin[u].items():out[r-1,k,m,36*a+b]+=c*v
    for n,c in ext(m):out[r-1,u,n,36*a+b]+=c*v
    for k,c in spec[b].items():out[r-1,u,m,36*a+k]+=c*v
    out[r-1,u,m,36*a+b]+=((2-r)*ss[36]+r*ss[37])*v
   for (j,i),c in T0.items():
    if j in m:continue
    n=(j,)+m
    for w,d in cl.pc.g(31-i,u).items():
     out[r,w,tuple(sorted(n)),36*a+b]-=F(c*h[i-16]*d,2)*v*cl.pc.sign(n)*(-1)**u.bit_count()
 return B.clean(out)

def joint(rad,a36):
 V=N.dual({(i,j):c for j,x in enumerate(rad) for i,c in x.items()})
 Z=a36(rad);out=[]
 for a,b in product(range(9),range(36)):
  p=defaultdict(F)
  for i,c in V[a].items():p[36*i+b]+=c
  for j,c in Z[b].items():p[36*a+j]+=c
  out.append(B.clean(p))
 return out

def project(a36):
 gs=B.compact_lie()
 tr=[[sum(v*b.get((j,i),0) for (i,j),v in a.items()) for b in gs] for a in gs]
 co=[{j:F(v) for j,v in enumerate(a) if v} for a in tr]
 inv=[L.solve(co,{j:F(1)}) for j in range(36)]
 As=[joint([{i:c for (i,k),c in a.items() if k==j} for j in range(16)],a36) for a in gs]
 cas=[defaultdict(F) for i in range(324)]
 for i,x in enumerate(inv):
  for j,c in enumerate(x):
   if c:
    for k,rad in enumerate(S.matprod(As[i],As[j])):
     for l,v in rad.items():cas[k][l]+=c*v
 cas=list(map(B.clean,cas))
 eye=[{i:F(1)} for i in range(324)]
 E={9:F(2),84:F(9,2),231:F(6)};ps={}
 for ty,e in E.items():
  z=eye
  for b,f in E.items():
   if b!=ty:z=S.matprod([lin([1/(e-f),-f/(e-f)],[r,s]) for r,s in zip(cas,eye)],z)
  assert sum(v.get(i,0) for i,v in enumerate(z))==ty
  assert S.matprod(z,z)==z
  ps[ty]=z
 for rad in cl.pc.label_maps()[:8]:
  u=joint(rad,a36)
  assert all(S.matprod(z,u)==S.matprod(u,z) for z in ps.values())
 assert all(lin([1,1,1],[ps[t][i] for t in TYPES])==eye[i] for i in range(324))
 return ps

def reduce(ty,P0,ws,a36,with_lift=False):
 w=[tuple(a+b for a,b in zip(i,j)) for i in N.vw for j in ws]
 bins=defaultdict(list)
 for i,u in enumerate(w):bins[u].append(i)
 old=[];recon={}
 for ii in bins.values():
  ix=[];p=[]
  for i in ii:
   if B.rank(B.matrix([*p,P0[i]]),len(p)+1)>len(p):
    ix.append(len(old));old.append(P0[i]);p.append(P0[i])
  for i in ii:
   c=L.solve(p,P0[i]) if P0[i] else []
   recon[i]={j:v for j,v in zip(ix,c) if v}
   assert lin(recon[i].values(),[old[j] for j in recon[i]])==P0[i]
 assert len(old)==ty
 def act(rad):return S.matprod([recon[i] for i in range(324)],S.matprod(joint(rad,a36),old))
 out=([w[next(iter(u))] for u in old],act,lambda x:S.on_spectator(recon,x))
 return (*out,lambda x:S.on_spectator(old,x)) if with_lift else out

def equiv_dimensions(ty):
 V=C['Counter'](C['V']);F3=C['power'](C['V'],3,True)
 Y=C['tensor'](V,C['power'](C['V'],2,True))
 last=(Y-V)-F3
 assert sum(last.values())==231
 Z={9:V,84:F3,231:last}[ty]
 return [C['mult'](C['tensor'](C['tensor'](C['spin'],C['power'](C['U'],2-r,True)),Z),
                  (1,1,1,1)) for r in range(2)]

def injection(z,down36):
 G,g=Q.A.Q.metric()
 out={}
 for a in range(9):
  raw=defaultdict(F)
  for (r,u,m,c),v in z.items():
   for b in range(9):
    if x:=g.get(9*a+b,0):
     raw[r,u,m,9*b+c]+=v*x;raw[r,u,m,9*c+b]-=v*x
  for (r,u,m,w),v in down36(B.clean(raw)).items():out[r,u,m,36*a+w]=v
 return out

def screen(exe,ty,y,ws,act,allow):
 assert not T.Gd(y)
 gs=S.groups(N.gs,act);X=[];profs=[]
 for r,d in enumerate(equiv_dimensions(ty)):
  c,p=S.panel(1,r,2,ws,gs,d,exe)
  X+=c;profs.append(p)
 Y=[T.Gd(q) for q in X]
 Z=Y+([allow] if allow is not None else [])
 rows=B.matrix([*Z,y]);p=S.modpiv(rows)
 r0=sum(j<len(Y) for _,j,_ in p);r1=sum(j<len(Z) for _,j,_ in p);r2=len(p)
 S.note('36 Lorentz parameter',ty,len(y),r0,r1,r2)
 out={'type':ty,'incoming_profiles':profs,'literal_support':len(y),'literal_sha256':A.digest(y),
      'modular_ranks':[r0,r1,r2]}
 if r1==r2:
  ii=[i for _,i,_ in p];kk=[k for k,_,_ in p]
  c=L.solve([Z[i] for i in ii],y,kk)
  r=lin(c,[X[i] if i<len(X) else {} for i in ii])
  x=F(c[ii.index(len(X))]) if len(X) in ii else F(0)
  assert lin([1,x],[T.Gd(r),allow or {}])==y
  out.update(compatible=True,allowed_vector_coefficient=str(x),primitive_support=len(r),
    primitive_sha256=A.digest(r),source_columns=ii,coefficients=list(map(str,c)))
 else:
  rank,ker,pp,mm=K.exact_kernel(Z)
  assert rank==r1
  out.update(compatible=False,characteristic_zero_rank=r1,augmented_minor=S.minor(rows,p),
   prior_rank_minor=S.minor(mm,pp),
   prior_kernel_basis_coefficients=[list(map(str,c)) for c in ker])
 return out

def field_and_restore():
 old=A.read('enlarged_null_field_rotations',W.FIELD)
 assert next(w for w in old['field_screens'] if w['input']=='omega_s')['compatible']
 assert next(w for w in old['field_screens'] if w['type']==1)['shared_allowed_coefficient']=='1/9'
 assert next(w for w in old['field_screens'] if w['type']==44)['compatible']
 r=A.read('spinor_input_homotopies',OLDRETURN)
 assert r['checked_H_e_polynomial_degrees']==[0,1,2]
 ob=A.read('null_rotation_obstruction',ROT)
 assert ob['signed_right_clifford_commutators_verified']==144
 C0,_,_=W.gamma_return()
 old=A.read('missing_36_spinor_return',NULL)
 assert old['return_coefficient_sha256']==[A.digest(x) for x in C0]
 reg=A.read('missing_36_spinor_regular',REG)
 assert all(x['parameter_verified_coefficients']==x['field_verified_coefficients']==[0,1,2] for x in reg['results'])
 h=W.h
 terms=defaultdict(F)
 comm=[]
 for a,(_,U) in enumerate(N.V):
  for (i,j),c in U.items():
   for (w,k),b in C0[i].items():
    if w//9<w%9:terms[a,31-j,w,k]+=F(c*h[j-16]*b,2)
  for c,(_,V) in enumerate(N.V):
   arr=defaultdict(F)
   for (i,j),s in U.items():
    for (k,l),t in V.items():
     if j+l!=47 or i==k:continue  # active 16+j,16+l dual means original sum 47
     arr[tuple(sorted((i,k)))]+=F(s*t*h[j-16],2)*(1 if i<k else -1)
   comm.append(B.clean(arr))
 assert all(comm[a*9+c]==lin([-1],[comm[c*9+a]]) for a in range(9) for c in range(9))
 assert B.clean(terms)
 return {'corrected_commutator_quadratic_in_radicals':True,
   'commutator_coefficients_sha256':[A.digest(x) for x in comm],
   'RR_kills_omega_v_in_null_cohomology':True,'Nprime_omega_s_is_boundary':True,
   'corrected_Nprime_tau_is_boundary_by_symmetry':True,
   'physical_active_terms':{'field_plus_C_chi_s':True,'parameter_minus_C_p_s':True,
      'nonzero_coefficients_each':len(B.clean(terms)),
      'field_coefficient_sha256':A.digest(B.clean(terms)),
      'parameter_coefficient_sha256':A.digest(lin([-1],[B.clean(terms)]))},
   'does_not_assume_corrected_commutation_on_v':True}

def solve(exe,checkpoint):
 A.read('triangular_36_pullback_audit',GATE)
 ws,a36,down36=T.representation(36);gs=S.groups(N.gs,a36)
 v=v_input(exe,ws,gs)
 y=rotate(v,a36);assert not T.Gd(y)
 Z=injection(P.T.S.Z,down36);assert not T.Gd(Z)
 ps=project(a36)
 assert S.on_spectator(ps[9],Z)==Z
 result=[]
 for ty in TYPES:
  w,act,down=reduce(ty,ps[ty],ws,a36)
  z=down(Z) if ty==9 else None
  result.append(screen(exe,ty,down(y),w,act,z))
  if checkpoint:checkpoint.write_text(json.dumps(result,indent=2)+'\n')
 return {'schema':'p05-full32-cartan-new-36-null-lorentz-v1',
   'length_one_36_sha256':W.BETA,'pinned_closure_sha256':GATE,
   'parameter_channels':result,'field_and_active':field_and_restore(),
   'scope':'Actual null-fibre cohomology readout only; no chain-level Lorentz lift or roster claim.'}
def main():
 p=argparse.ArgumentParser();p.add_argument('--checkpoint',type=Path);a=p.parse_args()
 with TemporaryDirectory(prefix='p05-36-null-lorentz-') as dd:
  exe=str(Path(dd)/'kernel')
  cpp=Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')
  cc=shutil.which('c++') or shutil.which('clang++');assert cc
  subprocess.run([cc,'-O3','-std=c++17',str(cpp),'-o',exe],check=True)
  print(json.dumps(solve(exe,a.checkpoint),indent=2))
if __name__=='__main__':main()
