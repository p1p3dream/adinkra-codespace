#!/usr/bin/env python3
"""Lift and verify the scalar antisymmetric second radical field/parameter identities."""
import json
import shutil
import subprocess
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory
import p05_full32_cartan_scalar_partner_second_radical as S

Q,A,B,L,cl=S.Q,S.A,S.B,S.L,S.cl
lin=S.lin
PREV='4f938531cee6a2cb7bca000548d2021146c2c61c5fbe0260c0c2cdb8c0f6eb48'

def apply(x,normal):
 out=defaultdict(F)
 for (r,u,m,inn),v in x.items():
  s=(-1)**u.bit_count()
  if normal:
   terms=((j,m[:i]+m[i+1:],s*(-1)**i) for i,j in enumerate(m))
  else:
   terms=((15-i,tuple(sorted((i,)+m)),s*S.h[i]*cl.pc.sign((i,)+m))
           for i in range(16) if i not in m)
  for j,q,c in terms:
   if j!=inn:
    a,b=sorted((j,inn))
    out[r,u,q,S.pi[a,b]]+=F(c,2)*v*(1 if j<inn else -1)
 return B.clean(out)

def zd(v):return Q.D(v)
def zn(v):return S.dN(v)

def bind(exe,gs,sig,u,w,old):
 row=old['spinor_length_one']
 g=S.groups(gs,lambda z:z)
 cols,prof=S.panel(1,0,0,S.W,g,1,exe,spinor=True)
 assert prof==row['bidegree_profiles'][0]
 a=lin(map(F,row['cleanup_coefficients']),cols)
 assert A.digest(a)==row['a_sha256'] and zd(a)==Q.radical(sig)
 p0=lin([1,-1,-1],[zn(a),Q.radical(u),S.R1(sig)])
 p1=lin([-1],[S.R1(u)])
 assert [A.digest(v) for v in (p0,p1)]==row['primitive_sha256']
 return p0,p1

def cert(rows,picks,columns,zcols):
 ks=[r for r,j,v in picks]; use=[j for r,j,v in picks]
 c=L.solve([columns[j] for j in use],rows,ks)
 b=lin(c,[zcols[j] for j in use])
 assert zd(b)==rows
 return b,c,use

def solve(exe,typ):
 old=A.read('scalar_partner_second_radical',PREV)
 sig,u,w,_=Q.bind()
 gs=B.compact_lie()
 p0,p1=bind(exe,gs,sig,u,w,old)
 pp,ev=S.projectors(gs)
 ww,act,down=S.reduced_spectator(typ,pp)
 g=S.groups(gs,act)
 rw,mw=Q.radical(w),S.R1(w)
 z0,z1,z2=map(down,[apply(p0,False),
  lin([1,1],[apply(p0,True),apply(p1,False)]),apply(p1,True)])
 y0,y1,y2=map(down,[apply(rw,False),
  lin([1,1],[apply(rw,True),apply(mw,False)]),apply(mw,True)])
 assert y0==down(S.R2(w))
 assert A.digest(y0)==old['second_radical_at_null_ghost_three_count_three'][str(typ)]['literal_sha256']
 assert not zd(z0)
 assert lin([1,1],[zn(z0),zd(z1)])==lin([-1],[y0])
 assert lin([1,1],[zn(z1),zd(z2)])==lin([-1],[y1])
 assert zn(z2)==lin([-1],[y2])
 cols=[];profiles=[]
 for r,k in enumerate(S.dims(1,1,typ)):
  z,row=S.panel(1,r,1,ww,g,k,exe);cols+=z;profiles.append(row)
 X=[zd(a) for a in cols]
 rows=B.matrix([*X,z0]); picks=S.modpiv(rows)
 rank0=sum(j<len(X) for _,j,_ in picks)
 out=dict(typ=typ,source_profiles=profiles,rank_mod_prime=rank0,
  rank_appended_mod_prime=len(picks),null_parameter_residue_support=len(z0),
  verified_dZ_equals_minus_delta_Y_coefficients=[0,1,2,3])
 S.note('parameter',typ,rank0,len(picks),len(z0),len(cols))
 if len(picks)>rank0:
  # Bound characteristic-zero rank with the true preceding ghost-zero complex.
  Z=[]
  for r,k in enumerate(S.dims(0,1,typ)):
   a,row=S.panel(0,r,1,ww,g,k,exe);Z+=a;profiles.append(row)
  X0=B.matrix([zd(a) for a in Z])
  p=S.modpiv(X0)
  assert len(X)-len(p)==rank0
  out.update(fixed_parameter_has_regular_lift=False,
   preceding_minor=S.minor(X0,p),augmented_minor=S.minor(rows,picks),
   scope='This tests the fixed p only, not changes by closed terms or field exactness.')
  return out
 b,c,use=cert(z0,picks,X,cols)
 q0=lin([1,-1],[zn(b),z1]);q1=lin([-1],[z2])
 assert zd(q0)==y0
 assert lin([1,1],[zn(q0),zd(q1)])==y1
 assert zn(q1)==y2
 assert [zd(b),lin([1,-1],[zn(b),q0]),lin([-1],[q1])]==[z0,z1,z2]
 out.update(fixed_parameter_has_regular_lift=True,
  b_source_columns=use,b_coefficients=list(map(str,c)),
  b_support=len(b),b_sha256=A.digest(b),
  q_support=[len(q0),len(q1)],q_sha256=[A.digest(v) for v in (q0,q1)],
  Y_support=[len(y0),len(y1),len(y2)],
  verified_dq_equals_Y_coefficients=[0,1,2],
  verified_db_minus_delta_q_equals_Z_coefficients=[0,1,2])
 return out

def main():
 import argparse
 p=argparse.ArgumentParser()
 p.add_argument('--type',type=int,choices=(36,84),required=True)
 args=p.parse_args()
 with TemporaryDirectory(prefix='p05-cartan-scalar-second-trait-') as tmp:
  exe=str(Path(tmp)/'kernel')
  cpp=Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')
  cc=shutil.which('c++') or shutil.which('clang++')
  assert cc
  subprocess.run([cc,'-O3','-std=c++17',str(cpp),'-o',exe],check=True)
  print(json.dumps(solve(exe,args.type),indent=2))

if __name__=='__main__':main()
