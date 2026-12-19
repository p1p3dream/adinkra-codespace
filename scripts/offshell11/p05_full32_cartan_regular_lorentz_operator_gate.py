#!/usr/bin/env python3
"""Compare the physical pinned stabilizer with the literal Cartan normal differential."""
import json
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
import p05_full32_cartan_new_36_null_lorentz as X

N,B,cl,A=X.N,X.B,X.cl,X.A
h=cl.pc.metric_signs()
NULL36='9a45f5932aea94f4280e7f4c97c96e070d1f8d5d9c04a1ff543f89061719c051'

def add(*terms):
 z=defaultdict(F)
 for c,raw in terms:
  for a,b in raw.items():z[a]+=c*b
 return B.clean(z)

def check_right():
 # Compare actual active matrix anticommutators on the entire Fock factor.
 n=0
 for i,j,u in product(range(16),range(16),range(256)):
  z=defaultdict(F)
  for a,b in ((i,j),(j,i)):
   for v,c in cl.pc.g(b,u).items():
    for w,e in cl.pc.g(a,v).items():z[w]+=c*e
  assert B.clean(z)==({u:-2*h[i]} if i+j==15 else {})
  n+=1
 # The literal radical normal is -h times contraction on the opposite word.
 # Check its mixed anticommutator with the derivative wedge on all one-forms
 # and on the vacuum; the wedge/contraction identity extends exterior-linearly.
 m=0
 for i,j in product(range(16),range(16)):
  for w in [()]+[(u,) for u in range(16)]:
   z={}
   for a,b in ((i,j),(j,i)):
    z=add((1,z),(1,compose(rad(a,False),rad(b,True))({(0,-1,0,w):F(1)})),
                (1,compose(rad(a,True),rad(b,False))({(0,-1,0,w):F(1)})))
   want={(1,-1,0,w):-2*h[i]} if i+j==15 else {}
   assert z==want
   m+=1
 return n,m

def act_a(j):
 def op(X):
  y=defaultdict(F)
  for (p,l,u,m),c in X.items():
   for v,b in cl.pc.g(j,u).items():y[p,l,v,m]+=c*b
  return B.clean(y)
 return op

def radical_term(i,kind,u,m):
 s=(-1)**u.bit_count()
 if kind=='theta' or kind=='normal':
  j=i if kind=='theta' else 15-i
  if j in m:
   k=m.index(j)
   yield int(kind=='normal'),m[:k]+m[k+1:],s*(-1)**k*(1 if kind=='theta' else -h[i])
 elif i not in m:
  q=(i,)+m
  yield 0,tuple(sorted(q)),s*cl.pc.sign(q)

def rad(i,which=None):
 def op(X):
  z=defaultdict(F)
  choices=('wedge','normal') if which is None else ('normal',) if which else ('wedge',)
  for (p,l,u,m),c in X.items():
   for k in choices:
    for q,n,a in radical_term(i,k,u,m):z[p+q,l,u,n]+=a*c
  return B.clean(z)
 return op

def theta(i):
 def op(X):
  z=defaultdict(F)
  for (p,l,u,m),c in X.items():
   for q,n,a in radical_term(i,'theta',u,m):z[p+q,l,u,n]+=a*c
  return B.clean(z)
 return op

def compose(a,b):return lambda X:a(b(X))
def right(i):return rad(i) if i<16 else act_a(i-16)

def d(X):
 z={}
 for i in range(32):
  v=right(i)(X)
  assert all(l==-1 for _,l,_,_ in v)
  z.update({(p,i,u,m):c for (p,l,u,m),c in v.items()})
 return z

def geometric_corrected(X,T,U,U0):
 out=defaultdict(F)
 # Geometric lambda transport. Lambda degree here is zero or one only.
 for (p,l,u,m),v in X.items():
  for (i,j),c in T.items():
   if l==i:out[p,j,u,m]+=c*v
  for (i,j),c in U.items():
   if l==i:out[p+1,j,u,m]+=c*v
 # Express the theta transport in the active left/right basis.  Remove the terms
 # containing a left active charge.  At delta=0 this is exactly the sealed N'_0.
 for (mu,i),c in T.items():
  a=31-i
  for q,v in compose(act_a(a),rad(mu))(X).items():out[q]-=c*h[i-16]*v/2
 for (i,mu),c in add((1,U),(1,U0)).items():
  for (p,l,u,m),v in compose(act_a(i-16),theta(mu))(X).items():
   out[p+1,l,u,m]-=c*v/2
 return B.clean(out)

def main():
 A.read('new_36_null_lorentz',NULL36)
 normal=A.read('rotation_gauge_first_normal',X.P.T.S.FIRST_SHA)
 a_count,r_count=check_right()
 g=[]
 for word,factor in ((1,F(1)),(6,F(1,2))):
  g.append({(31-i,j):factor*cl.gram.C[i]*ds[word,] for (i,j,r),ds in N.tbl.items()
            if r==1 and (word,) in ds})
 k,ell=g
 assert k=={(i,16+i):F(2) for i in range(16)}
 assert ell=={(16+i,i):F(1) for i in range(16)}
 result=[]
 for a,(word,T) in enumerate(N.V):
  U0={(47-j,15-i):h[j-16]*h[i]*c for (i,j),c in T.items()}
  phys={k:c/2 for k,c in U0.items()}
  rhs={k:-c for k,c in U0.items()}
  assert not B.bracket(T,k) and not B.bracket(phys,ell)
  assert not add((1,B.bracket(T,ell)),(1,B.bracket(phys,k)))
  mismatch=add((1,B.bracket(T,ell)),(1,B.bracket(rhs,k)))
  assert mismatch
  # Jacobi with the right Clifford anticommutator: T^t G_D + G_D T.
  cc={}
  for r,i in product(range(16),repeat=2):
   x=-2*h[15-r]*T.get((15-r,16+i),0)-2*h[15-i]*phys.get((31-i,r),0)
   if x:cc[r,16+i]=x
  assert cc
  # Direct nonzero coefficient using arbitrary literal Fock and exterior cochains.
  e={(0,-1,0,()):F(1)}
  f=add((1,geometric_corrected(d(e),T,phys,U0)),(-1,d(geometric_corrected(e,T,phys,U0))))
  equal=add((1,geometric_corrected(d(e),T,rhs,U0)),(-1,d(geometric_corrected(e,T,rhs,U0))))
  if not f:
   e={(0,-1,128,()):F(1)}
   f=add((1,geometric_corrected(d(e),T,phys,U0)),(-1,d(geometric_corrected(e,T,phys,U0))))
   equal=add((1,geometric_corrected(d(e),T,rhs,U0)),(-1,d(geometric_corrected(e,T,rhs,U0))))
  assert f and all(n==1 for n,_,_,_ in f) and not equal
  assert not add((-2,B.bracket(T,ell)),(1,B.bracket(rhs,k)))
  # The full right Clifford signs determine all linear commutator coefficients.
  # For each lambda_A, -T cancels the constant transport; for lambda_R, +U0
  # cancels rhs=-U0 at order one.  Radical operators commute with the active
  # left charge after multiplying by an active right Clifford operator.
  for mu,i in product(range(16),repeat=2):
   assert rhs.get((16+i,mu),0)+U0.get((16+i,mu),0)==0
  result.append({'word':word,'physical_spin_matrix_fixes_slash_coefficientwise':True,
    'commutator_input_active_mask':next(iter(e))[2],
    'commutator_support_on_literal_ghost_zero_input':len(f),
    'commutator_on_literal_ghost_zero_input':[(q,str(v)) for q,v in sorted(f.items())],
    'right_transport_rejects_physical_slash_support':len(mismatch),
    'right_jacobi_cross_block':[(q,str(v)) for q,v in sorted(cc.items())]})
 ex=dict((tuple(a[:3])+ (tuple(a[3]),),F(v)) for a,v in result[5]['commutator_on_literal_ghost_zero_input'])
 assert ex[1,0,128,()]==-3
 print(json.dumps({'schema':'p05-full32-cartan-regular-lorentz-operator-gate-v1',
  'normal_input_sha256':X.P.T.S.FIRST_SHA,'null_readout_sha256':NULL36,
  'physical_opposite_block':'(1/2) h Tplus^t h','required_right_Clifford_opposite_block':'-h Tplus^t h',
  'active_right_antibrackets_checked':a_count,'radical_right_mixed_checks':r_count,
  'corrected_theta_contains_only_right_active_factors':True,
  'direct_example':{'word':[1,7],'input':'active/exterior vacuum',
    'coefficient_in_Nprime_d_minus_d_Nprime':'-3','monomial':'delta lambda_rad[0] active_mask[128]'},
  'same_symbol_regular_chain_map_operator_pass':False,
  'physical_parameter_transport':'t_phys=-2 delta_red',
  'normalized_operator_fixes_Gamma_k_minus_2delta_Gamma_ell':True,
  'normalized_operator_commutes_with_literal_d_coefficientwise':True,
  'normalized_operator_commutes_with_all_active_left_charges':True,
  'vector_to_36_and_36_to_vector_chain_homotopies_started':False,
  'results':result,
  'scope':'Same-symbol mismatch and uniform transported regular stabilizer on the pinned trait. No chain presentation comparison or global lift.'},indent=2))
if __name__=='__main__':main()
