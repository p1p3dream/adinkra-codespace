#!/usr/bin/env python3
"""Directly verify the spinor field identity, independent of torsion-free cancellation."""
import json
import shutil
import subprocess
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory
import p05_full32_cartan_scalar_spinor_pair_coherence as C

G,T,S,Q,A,B,cl=C.G,C.T,C.S,C.Q,C.A,C.B,C.cl
lin=S.lin
PAIR='d8826adb2a36a87d99a32c69636b724c63f757e70a3f6f1d3db7af0dd8afce24'
AUDIT='fc28e61e7268ab32f9660352fe0292f52032d8e1fb132a16724a491a503d3049'

def pack(x):
 return {(r,u,m,(16*i+j)*16+k):v for (r,u,m,i,j,k),v in x.items()}

def unpack(x):
 return {(r,u,m,e//256,e//16%16,e%16):v for (r,u,m,e),v in x.items()}

def antisymmetric(b):
 return B.clean({
  (r,u,m,S.pi[i,j]):(b.get((r,u,m,i,j),0)-b.get((r,u,m,j,i),0))/2
  for r,u,m,i,j in set((r,u,m,min(i,j),max(i,j)) for r,u,m,i,j in b if i!=j)})

def field_terms(p,q):
 out=defaultdict(F)
 for (r,u,m,k),v in p.items():
  for i in range(16):
   j=15-i
   out[r,u,m,i,j,k]-=2*S.h[i]*v
   out[r,u,m,k,i,j]+=S.h[i]*v
   out[r,u,m,i,k,j]+=S.h[i]*v
 for v,normal in q:
  for (r,u,m,e),c in v.items():
   j,k=S.pairs[e]
   s=(-1)**u.bit_count()
   if normal:
    terms=((i,m[:t]+m[t+1:],s*(-1)**t) for t,i in enumerate(m))
   else:
    terms=((15-i,tuple(sorted((i,)+m)),s*S.h[i]*cl.pc.sign((i,)+m))
           for i in range(16) if i not in m)
   for i,n,f in terms:
    b=c*f
    out[r,u,n,i,j,k]-=b;out[r,u,n,j,i,k]-=b
    out[r,u,n,i,k,j]+=b;out[r,u,n,k,i,j]+=b
 return B.clean(out)

def solve(exe):
 rec=A.read('scalar_spinor_pair_coherence',PAIR)
 prior=A.read('enlarged_pullback_audit',AUDIT)
 assert prior['new_second_homotopy_sha256']==PAIR
 a,b=C.lift_b(exe,B.compact_lie())
 sig,u,w,_=Q.bind()
 p0=lin([1,-1,-1],[T.zn(a),Q.radical(u),S.R1(sig)])
 p1=lin([-1],[S.R1(u)])
 lr=A.read('scalar_partner_second_radical',T.PREV)['spinor_length_one']
 assert [A.digest(p) for p in (p0,p1)]==lr['primitive_sha256']
 o0,o1=C.coeff(a,b,False),C.coeff(a,b,True)
 vals={8:o0}
 for i,j,s,c in rec['active_label_recovery']:
  vals[j]=lin([1/F(c)],[C.act(s,vals[i])])
 ka=rec['active_opposite_bracket']
 g=lin([1/F(ka),1/F(ka)],[C.active(vals[8],7),C.active(vals[7],8)])
 assert A.digest(g)==rec['ghost_zero_J_s_sha256']
 assert all(C.active(g,i)==vals[i] for i in range(16))
 # Each of the 16 radical coefficients of d0 is literal wedge on top.
 for i in range(16):
  defect={(r,u,tuple(sorted((i,)+m)),j,k,l):v
          for (r,u,m,j,k,l),v in g.items() if i not in m}
  assert not defect
 je=lin([1,-1],[unpack(T.zn(pack(g))),o1])
 assert A.digest(je)==rec['J_e_sha256']
 assert not G.poly((0,1,o0),(0,-1,C.active(g,8)),(1,1,o1),(1,-1,unpack(T.zn(pack(g)))),(1,1,je))
 ba=antisymmetric(b)
 q0=lin([1,-1,-1],[T.zn(ba),T.apply(p0,True),T.apply(p1,False)])
 q1=lin([-1],[T.apply(p1,True)])
 p2,ev=S.projectors(B.compact_lie())
 prev=A.read('scalar_second_radical_trait',G.ANTI)
 for s in (36,84):
  _,_,down=S.reduced_spectator(s,p2)
  assert [A.digest(down(q)) for q in (q0,q1)]==prev['projections'][str(s)]['q_sha256']
 O=[field_terms(p0,[(q0,False)]),
    field_terms(p1,[(q0,True),(q1,False)]),
    field_terms({},[(q1,True)])]
 dd=[unpack(T.zd(pack(je))),unpack(T.zn(pack(je))),{}]
 assert dd==O
 return {'schema':'p05-full32-cartan-scalar-spinor-pair-direct-field-v1',
  'pair_coherence_sha256':PAIR,'enlarged_pullback_sha256':AUDIT,
  'active_lambda_coefficient_checks':16,'radical_lambda_coefficient_checks':16,
  'all_spinor_inputs':16,'symmetric_channel_dimensions':[1,9,126],
  'parameter_coefficients_checked':[0,1],
  'field_coefficients_checked':[0,1,2],
  'literal_O_e_support_by_delta':[len(v) for v in O],
  'literal_O_e_sha256_by_delta':[A.digest(v) for v in O],
  'field_identity_directly_verified':True,
  'scope':'Direct coefficient check of saved second homotopies, not a rerun of the enlarged gauge bracket proof.'}

def main():
 with TemporaryDirectory(prefix='p05-scalar-pair-field-') as tmp:
  src=Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')
  exe=str(Path(tmp)/'kernel')
  cc=shutil.which('c++') or shutil.which('clang++')
  assert cc
  subprocess.run([cc,'-O3','-std=c++17',str(src),'-o',exe],check=True)
  print(json.dumps(solve(exe),indent=2))

if __name__=='__main__':main()
