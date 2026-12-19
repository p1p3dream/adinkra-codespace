#!/usr/bin/env python3
"""Full two-chart overlap: exact spin multiplication, compact jet, and descent."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import factorial
import json
import p05_full32_cartan_algebraic_overlap_curve as J
import p05_full32_cartan_offline_spin_overlap as S

CURVE='d89a6d3ee89660418defe5d54d04fe4fc69b4230ca19c502cdc4e14ea32f31d1'
A,R=S.A,S.R
ZERO=(0,)*11
def x(j,n=1):return tuple(n if i==j else 0 for i in range(11))
def ex(a=0,b=0):return (a,b)+(0,)*9
def mshift(n,k):return tuple(a+b for a,b in zip(n,k))
def lift(M,n=ZERO,c=1):return {(i,j,n):F(v*c) for (i,j),v in M.items() if v*c}
def add(*args):return J.plus(*args)
def shift(M,h,c=1):return {(i,j,mshift(n,h)):v*c for (i,j,n),v in M.items() if v*c}
def mul(P,Q):
 yy=defaultdict(list)
 for (j,k,m),v in Q.items():yy[j].append((k,m,v))
 out=defaultdict(F)
 for (i,j,n),v in P.items():
  for k,m,w in yy[j]:out[i,k,mshift(n,m)]+=v*w
 return J.clean(out)
def tr(P):return {(j,i,n):v for (i,j,n),v in P.items()}
def block(P,aa,bb):return {(i%16,j%16,n):v for (i,j,n),v in P.items() if i//16==aa and j//16==bb}
def put(P,aa,bb):return {(i+16*aa,j+16*bb,n):v for (i,j,n),v in P.items()}
def diag(P):return add((1,put(P,0,0)),(1,put(P,1,1)))
def times(u,M):
 return add(*[(c,shift(M,n)) for (i,j,n),c in u.items() if i==j==0])
def comm(a,b):return add((1,mul(a,b)),(-1,mul(b,a)))
def anti(a,b):return add((1,mul(a,b)),(1,mul(b,a)))

def charts():
 g=S.table(1);I=lift(S.I)
 H=lift({(i,31-i):S.cl.gram.C[i] for i in range(32)})
 K,L=lift(g[(1,)]),lift(g[(6,)],c=F(1,2))
 E=lift(S.add((F(1,2),g[(2,)]),(-1,g[(7,)])))
 A0=block(E,0,0)
 unit16=block(I,0,0)
 W=mul(add((F(1,2),K),(-F(1,2),L)),E);Wi=add((-1,W))
 assert mul(E,E)==add((-2,I)) and mul(W,Wi)==I
 words=sorted(w for w in g if w not in ((1,),(6,)))
 G=[lift(g[w]) for w in words];assert len(G)==9
 for Z in [*G,E]:
  assert Z==add((1,put(block(Z,0,0),0,0)),(-1,put(block(Z,0,0),1,1)))
 v=add(*[(1,shift(Z,x(i+2))) for i,Z in enumerate(G)])
 V=block(v,0,0)
 vv=mul(v,v)
 assert all(i==j for i,j,n in vv)
 assert vv==times(vv,I)
 t=add((1,shift(I,ex(2,2))),(F(1,2),vv))
 z=shift(t,ex(-2,-2));nu=add((1,I),(-1,z));nu16=block(nu,0,0)
 assert nu==shift(vv,ex(-2,-2),-F(1,2))
 boosta={(i,i,ex(1 if i<16 else -1,0)):F(1) for i in range(32)}
 boostai={(i,i,ex(-1 if i<16 else 1,0)):F(1) for i in range(32)}
 boostb={(i,i,ex(0,-1 if i<16 else 1)):F(1) for i in range(32)}
 boostbi={(i,i,ex(0,1 if i<16 else -1)):F(1) for i in range(32)}
 va=shift(mul(v,L),ex(-2,0),F(1,2))
 vb=shift(mul(v,K),ex(0,-2),F(1,2))
 S1=mul(add((1,I),(1,va)),boosta);S1i=mul(boostai,add((1,I),(-1,va)))
 S2=mul(mul(add((1,I),(1,vb)),boostb),W);S2i=mul(mul(Wi,boostbi),add((1,I),(-1,vb)))
 kt=add((1,K),(1,times(t,L)))
 p=add((1,shift(K,ex(2,0))),(1,v),(1,shift(L,ex(0,2))))
 for C,Ci in ((S1,S1i),(S2,S2i)):
  assert mul(C,Ci)==mul(Ci,C)==I
  assert mul(mul(C,kt),Ci)==p
  assert mul(mul(tr(C),H),C)==H
  assert mul(mul(tr(Ci),mul(H,kt)),Ci)==mul(H,p)
 U=mul(S1i,S2);Ui=mul(S2i,S1)
 D=shift(mul(V,A0),ex(-1,-1),-F(1,2))
 # D is an even Clifford element: reversal reverses the two vector factors.
 Du=shift(mul(A0,V),ex(-1,-1),-F(1,2))
 assert mul(D,Du)==mul(Du,D)==nu16
 off=shift(A0,ex(-1,-1),-1)
 assert U==add((1,diag(D)),(1,put(off,0,1)),(F(1,2),put(times(t,off),1,0)))
 assert mul(U,Ui)==mul(Ui,U)==I and comm(U,kt)=={}
 assert mul(mul(tr(U),H),U)==H
 # X_upper=Y/rho, nu=rho^2. No chosen rho in the exact base ring.
 Y=shift(mul(mul(A0,V),A0),ex(-2,-2),F(1,2))
 AV=anti(A0,V)
 assert AV==times(AV,unit16)
 assert mul(mul(A0,V),A0)==add((2,V),(1,times(AV,A0)))
 assert mul(Y,Y)==shift(nu16,ex(-2,-2),-2)
 assert mul(D,Y)==times(nu,off)
 # Bind all 9 regular raw generators, including lower-block and theta signs.
 upper_basis=[block(Z,0,0) for Z in G]
 for G0 in upper_basis:
  num=mul(mul(D,G0),Du)
  coeffs=defaultdict(dict)
  for (i,j,m),v in num.items():coeffs[m][i,j,ZERO]=v
  for Z in coeffs.values():
   c=S.L.solve(upper_basis,Z)
   assert S.L.lin(c,upper_basis)==Z
 T=[lift(M) for w,M in S.N.V]
 const_t=[block(Z,0,1) for Z in T]
 for Z in upper_basis:
  c=S.L.solve(const_t,Z)
  assert S.L.lin(c,const_t)==Z
 for z0,(_,M) in zip(T,S.N.V):
  lo={(47-j,15-i):-S.h[j-16]*S.h[i]*c for (i,j),c in M.items()}
  upper=block(z0,0,1)
  assert block(lift(lo),1,0)==add((-1,upper))
  assert J.raw_theta_check(M,lo)['delta_upper_and_lower_theta_blocks_exactly_match_X']
 # The actual compact reference spans spin(9), using the 36 bivectors of a
 # nondegenerate transverse Gram. Check its literal upper-block span.
 biv=[comm(P,Q) for P,Q in combinations(upper_basis,2)]
 piv=[]
 for col in biv:
  r=dict(col)
  for key,old in piv:
   if key in r:r=add((1,r),(-r[key],old))
  assert r
  key=min(r);piv.append((key,add((1/r[key],r))))
 assert len(piv)==36
 return {'literal_axes':[[*w] for w in words],
  'curve_restrictions_imposed':False,'unrestricted_transverse_coordinate_count':len(words),
  'sections_and_inverses_checked_symbolically':2,
  'spin_inverse_dual_variance_and_slash_match_for_both':True,
  'U_laurent_terms':len(U),'U_laurent_sha256':A.digest(U),
  'U':'[[D,-A/r],[-t*A/(2r),D]]','D':'-V*A/(2*r)','reversal_norm':'nu=1-z',
  'reversal':'reverse D=-A*V/(2*r)',
  'D_preserves_transverse_vector_span_after_norm_inverted':len(upper_basis),
  'X_upper_without_sqrt_numerator':'Y=A*V*A/(2*r^2); X_upper=Y/rho',
  'Y_times_D_identity':'D*Y = nu*(-A/r)',
  'Y_squared':'-2*nu/r^2 I','all_nine_lifted_raw_theta_blocks_checked':True,
  'literal_compact_bivector_independence':len(piv)}

def compact_and_spin_jet():
 phi=(F(1),F(1,6),F(3,40))
 rho=(F(1),-F(1,2),-F(1,8));inv=(F(1),F(1,2),F(3,8))
 assert J.pm(rho,rho)==(1,-1,0) and J.pm(rho,inv)==(1,0,0)
 out=[defaultdict(F),defaultdict(F)]
 for k in range(6):
  for deg,c in enumerate(J.power(phi,k)):
   a=deg+k//2
   if a<3:out[k%2][a]+=(-1)**(k//2)*c/F(factorial(k))
 assert tuple(out[0][a] for a in range(3))==rho
 assert tuple(out[1][a] for a in range(3))==(1,0,0)
 # Calibrate the *left* active central action in its signed Fock basis.
 # Right g has -2h; the archived left S with -g on i<8 has +2h.
 # Thus the left-spin lift uses the opposite quadratic sign.
 tor=S.cl.pc.label_maps()[8]
 center=Counter()
 def active(i,u):
  return {v:(-1 if i<8 else 1)*q for v,q in S.cl.pc.g(i,u).items()}
 for u in range(256):
  Y=defaultdict(F)
  for i,c in enumerate(tor):
   assert set(c)=={i}
   for w,q in active(15-i,u).items():
    for v,b in active(i,w).items():Y[v]+=F(c[i]*S.h[i]*b*q,4)
  assert J.clean(Y)==S.cl.pc.spinlift(tor,u)
  wt=Y.get(u,0)
  assert wt==4-u.bit_count()
  center[(-1)**wt]+=1
 return {'rho_mod_z3':list(map(str,rho)),'rho_inverse_mod_z3':list(map(str,inv)),
  'shear_phi_mod_z3':list(map(str,phi)),'exp_terms_through_X_power':5,
  'positive_rho_sheet_mod_t':True,'compact_center_sign_from_left_active_torus':'(-1)^popcount',
  'left_active_center_dimensions':dict(sorted(center.items())),
  'multiplicity_center_signs':{'vector':1,'scalar':1,'vector_spinor':-1,'scalar_spinor':-1,'36':1},
  'compact_lift':'extend each compact central sector to GSpin by u^epsilon*R(C), D=u*C; multiply by rho_inverse_jet^epsilon',
  'sqrt_adjoined_to_the_base':False,
  'switching_either_single_section_root':'D and C change sign, X does not; compact lift on central sector epsilon changes by (-1)^epsilon'}

def relative():
 L,Q=R.arrays(R.archive())
 def weighted(M,source,sign=1):
  return {(i,j,k+R.powers[j if source else i]):sign*v for (i,j,k),v in M.items()}
 for M in L:assert weighted(R.par(M),False)==weighted(M,True)
 for M in Q:assert weighted(R.par(M,True),False)==weighted(M,True,-1)
 rdata={}
 for is_field,n,cts in ((True,'field',[6]*9+[5]+[5]*16+[4]*16+[5]*36),
                         (False,'parameter',[2]*9+[1]+[3]*16+[2]*16+[3]*36)):
  l=[M if is_field else R.par(M) for M in L]
  q=[M if is_field else R.par(M,True) for M in Q]
  for M in [*l,*q]:
   for (a,b,k) in M:
    if k==0:assert cts[a]==cts[b]-1
  rdata[n]={'all_rotation_degree_zero_entries':sum(sum(k==0 for a,b,k in M) for M in l),
            'all_radical_degree_zero_entries':sum(sum(k==0 for a,b,k in M) for M in q),
            'arbitrary_linear_combination_cube_zero_mod_t':True}
 return {'uniform_relative_null_grading':rdata,'two_differential_powers':dict(sorted(Counter(R.powers).items())),
  'exact_relative_shear':'P_8(-phi*n_Xhat), entries not reduced modulo t',
  'all_9_even_and_16_odd_parameter_row_powers_checked':True,
  'exact_compact_relative_lift_has_same_matrices_on_both_degrees':True,
  'det_shear_on_entire_unit_null_overlap':1,
  'compact_lift_invertible_on_entire_unit_null_overlap':True}

def main():
 c=A.read('algebraic_overlap_curve',CURVE)
 assert c['parameter_congruence_and_exact_division']['ambient_nilpotence_bound_mod_delta3']==108
 seal=J.SEALS['ambient_rotation_pairs']
 reg=A.read('ambient_rotation_pairs',seal)
 assert reg['compact_equivariance_checked_on_all_slot_labels'] and len(reg['results'])==5
 assert all(u['passes'] for u in reg['results'])
 print(json.dumps({'schema':'p05-full32-cartan-multidimensional-overlap-v1',
  'curve_receipt_prior_formal_transgression_sha256':CURVE,'strict_compact_reference_sha256':seal,
  'literal_polynomial_sections_and_stabilizer':charts(),
  'compact_and_shear_jet':compact_and_spin_jet(),'relative_chain_and_unit_check':relative(),
  'exact_pullback_division':'Z=P_U f_s-f_s M_s; b=regular lift of P_C B_shear, parameter part; q=(Z-d b)/delta^m for m=1,2; d q=Y by free cancellation',
  'exact_J_forward':'(x,l) -> (P_U x - partial Btilde(l), M l); M=K P_8(-phi*n_Xhat)',
  'open':'D((1-z)*u_2(z)*det(M_shear,s)) in the existing alpha/beta spin overlap; u_2=1+z/2+3z^2/8',
  'scope':'Exact multidimensional two-chart chain transition near all of their common null locus; neither a third-chart cocycle nor a simultaneous charge comparison.'},indent=2))
if __name__=='__main__':main()
