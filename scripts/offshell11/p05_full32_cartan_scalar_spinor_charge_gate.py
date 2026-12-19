#!/usr/bin/env python3
"""Certify single-charge action and the scalar-input pair coherence."""
import json
import shutil
import subprocess
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory

import p05_full32_cartan_scalar_second_radical_trait as T

S,Q,A,B,cl=T.S,T.Q,T.A,T.B,T.cl
lin=S.lin
zd,zn=T.zd,T.zn
ANTI='cfcbe5143dfb403418b621515dd06049412f2a6243e412b49f7d25da59e2aa72'

def normal_scalar(v):
 out=defaultdict(F)
 for (r,u,m),c in v.items():
  for i,j in enumerate(m):out[r,u,m[:i]+m[i+1:],j]+=c*(-1)**(i+u.bit_count())
 return B.clean(out)

def symmetric(x,normal):
 out=defaultdict(F)
 for (r,u,m,inn),v in x.items():
  s=(-1)**u.bit_count()
  if normal:
   terms=((j,m[:i]+m[i+1:],s*(-1)**i) for i,j in enumerate(m))
  else:
   terms=((15-i,tuple(sorted((i,)+m)),s*S.h[i]*cl.pc.sign((i,)+m))
           for i in range(16) if i not in m)
  for j,q,c in terms:
   a,b=sorted((j,inn))
   out[r,u,q,16*a+b]+=F(c,1 if a==b else 2)*v
 return B.clean(out)

def metric(x):
 return {(r,u,m,16*i+15-i):v*S.h[i] for (r,u,m),v in x.items() for i in range(8)}

def d(x):
 return poly(*[(k,1,zd(v)) for k,v in enumerate(x)],
             *[(k+1,1,zn(v)) for k,v in enumerate(x)])

def poly(*terms):
 buf=defaultdict(list)
 for k,c,v in terms:buf[k].append((c,v))
 out=[lin([c for c,v in buf[i]],[v for c,v in buf[i]]) for i in range(max(buf,default=-1)+1)]
 while out and not out[-1]:out.pop()
 return out

def R(x,scalar=False):
 f,g=(Q.radical,normal_scalar) if scalar else (
  lambda v:symmetric(v,False),lambda v:symmetric(v,True))
 return poly(*[(k,1,f(v)) for k,v in enumerate(x)],*[(k+1,1,g(v)) for k,v in enumerate(x)])

def diff(x,y,shift=0):
 return poly(*[(k,1,v) for k,v in enumerate(x)],*[(k+shift,-1,v) for k,v in enumerate(y)])

def solve(exe):
 old=A.read('scalar_partner_second_radical',T.PREV)
 anti=A.read('scalar_second_radical_trait',ANTI)
 assert anti['input_sha256']==T.PREV
 for x in anti['projections'].values():
  assert x['fixed_parameter_has_regular_lift']
  assert x['verified_dq_equals_Y_coefficients']==x['verified_db_minus_delta_q_equals_Z_coefficients']==[0,1,2]
 sig,u,w,_=Q.bind()
 gs=B.compact_lie()
 cols,_=S.panel(1,0,0,S.W,S.groups(gs,lambda z:z),1,exe,spinor=True)
 rec=old['spinor_length_one']
 a=lin(map(F,rec['cleanup_coefficients']),cols)
 assert A.digest(a)==rec['a_sha256']
 p0=lin([1,-1,-1],[zn(a),Q.radical(u),normal_scalar(sig)])
 p1=lin([-1],[normal_scalar(u)])
 assert [A.digest(x) for x in (p0,p1)]==rec['primitive_sha256']
 p=[p0,p1];t=[sig,u];chi=R([w],scalar=True)
 assert diff(d([a]),R(t,scalar=True))==[{},*p]
 assert d(p)==[{},*chi]
 # Symmetric charge action, including diagonal entries: compare the entire symmetric tensor.
 Y=diff(R(chi),[metric(w)],1)
 assert not Y
 ra=R([a])
 assert all(len(m)==16 for r,u,m,e in a)
 assert not symmetric(a,False)
 assert ra==[{},symmetric(a,True)]
 b=lin([-1],[ra[1]])
 z=poly(*[(k,1,v) for k,v in enumerate(R(p))],(0,1,metric(sig)),(1,1,metric(u)))
 assert d([b])==z
 # Scalar-slot second defect has no K term; K is zero there.
 # On e_s the antisymmetric q cancels and symmetric q=0.
 # On s_s the complete symmetric bracket is -2(R_(i a_j)+delta b_(ij)).
 O=poly((1,1,ra[1]),(1,1,b))
 assert not O
 C=S.C
 sym=C['power'](C['U'],2)
 assert sym==C['Counter']({0:1})+C['Counter'](C['V'])+C['power'](C['V'],4,True)
 return {
  'schema':'p05-full32-cartan-scalar-spinor-charge-gate-v1',
  'input_spinor_primitive_sha256':T.PREV,'input_antisymmetric_trait_sha256':ANTI,
  'd_a_minus_R_t_equals_delta_p':True,'d_p_equals_delta_chi':True,
  'symmetric_representation_dimensions':[1,9,126],
  'symmetric_components_checked_together':136,
  'R_sym_chi_equals_delta_h_omega':True,'R0_sym_a_zero':True,
  'symmetric_b_sha256':A.digest(b),'symmetric_b_support':len(b),
  'symmetric_Z_support_by_delta_degree':[len(v) for v in z],
  'symmetric_d_b_equals_R_sym_p_plus_h_t':True,
  'previous_antisymmetric_b_q_bound_without_replay':True,
  'first_homotopy_on_four_slots':{
   'e_scalar':'0','s_scalar':'a','e_spinor':'q_antisymmetric',
   's_spinor':'b_antisymmetric+b_symmetric'},
  'scalar_input_pair_coherence_on_both_slots':'literal zero for all symmetric pairs; second homotopy J=0',
  'scope':'Pinned-line relative presentation map. Spinor-input pair coherence and strict closure not established.'
 }

def main():
 with TemporaryDirectory(prefix='p05-scalar-spinor-charge-gate-') as tmp:
  exe=str(Path(tmp)/'kernel')
  src=Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')
  cc=shutil.which('c++') or shutil.which('clang++')
  assert cc
  subprocess.run([cc,'-O3','-std=c++17',str(src),'-o',exe],check=True)
  print(json.dumps(solve(exe),indent=2))

if __name__=='__main__':main()
