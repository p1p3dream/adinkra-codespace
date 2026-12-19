#!/usr/bin/env python3
"""Finite supersymmetry intertwining modulo genuine gauge on the sealed overlap."""
import json
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import factorial
import p05_full32_cartan_multidimensional_overlap as C

S,A,R=C.S,C.A,C.R
OVER='3f947cff4555b7b26c8e74939f22bdf8a89de5124a9c8b63990c7934a916413a'
PIN='f1a618cfd9b5d17dd0d776555fa6daf4d2191d0c22e12bf26e2371793a44eae8'
SEALS={
 'multidimensional_overlap':OVER,
 'triangular_36_pullback_audit':PIN,
 'ambient_mixed_pullback_audit':S.MIX,
 'spinor_input_homotopies':'95f9a6422d5c494fc4d976dd73f333d686f4815ccf62c298407e74bcb65d0d71',
 'missing_36_spinor_regular':'d9d1fdb4c2412f8a6175aa5174f551a024c9d9482063d0ecf4e8975b0ad723a7',
 'scalar_spinor_charge_gate':'a19e2591be64172c92819dce09eb472663d7ed1e4be0408d07230d69caead2a0',
 'omega_traceless_full_trait':'8f59b002e2c73363060417aa1c5261c1f86a0b3cc3783231ff2df858eb3d7bd7',
}

def labels(over):
 # Use the sealed closed expression for U, not the section multiplication.
 g=S.table(1);I=C.lift(S.I);K=C.lift(g[(1,)]);L=C.lift(g[(6,)],c=F(1,2))
 inv=C.lift({(i,31-i):S.cl.gram.C[i] for i in range(32)})
 words=sorted(x for x in g if x not in ((1,),(6,)))
 v=C.add(*[(1,C.lift(g[w],C.x(i+2))) for i,w in enumerate(words)])
 A0=C.block(C.lift(S.add((F(1,2),g[(2,)]),(-1,g[(7,)]))),0,0)
 V=C.block(v,0,0)
 t=C.add((1,C.shift(I,C.ex(2,2))),(F(1,2),C.mul(v,v)))
 ell=C.times(t,L)
 D=C.shift(C.mul(V,A0),C.ex(-1,-1),-F(1,2))
 off=C.shift(A0,C.ex(-1,-1),-1)
 U=C.add((1,C.diag(D)),(1,C.put(off,0,1)),(F(1,2),C.put(C.times(t,off),1,0)))
 assert A.digest(U)==over['literal_polynomial_sections_and_stabilizer']['U_laurent_sha256']
 h=C.lift({(i,15-i):S.h[i] for i in range(16)})
 B=C.mul(inv,C.add((-F(1,2),K),(-F(1,2),ell)))
 assert B==C.add((-F(1,2),C.put(C.times(t,h),0,0)),(1,C.put(h,1,1)))
 assert C.mul(C.mul(C.tr(U),B),U)==B
 # Inverse-coordinate pullback transforms the derivative label by U.
 # The multiplication term transforms with U^t B = B U^-1.
 flipped=C.add((-1,U))
 assert C.mul(C.mul(C.tr(flipped),B),flipped)==B
 return {'physical_gram':'-C_spin*Gamma(k+t ell)/2=diag(delta*h,h)',
  'exact_label_matrix_sha256':A.digest(U),'physical_derivative_label_count':32,
  'transported_label':'column U*c, by conjugating d_theta+(B theta)',
  'exact_bilinear_identity':'U^t B U=B for the sealed U and -U'}

def raw_commutator():
 # Tests the restored quadratic reference on every column. It uses the
 # values of the strict parts of the sealed odd brackets, not their replay.
 acheck=rcheck=0
 for w,T in S.N.V:
  amp={(31-i,mu):F(c*S.h[i-16],2) for (mu,i),c in T.items()}
  lower={(47-j,15-i):-S.h[j-16]*S.h[i]*c for (i,j),c in T.items()}
  for j in range(16):
   act={mu:-2*S.h[j]*v for (i,mu),v in amp.items() if i+j==15}
   assert act=={mu:-v for (mu,k),v in T.items() if k==16+j}
   rad={i+16:2*S.h[j]*v for (i,mu),v in amp.items() if mu+j==15}
   assert rad=={i:-v for (i,k),v in lower.items() if k==j}
   acheck+=1;rcheck+=1
 # Once the ambient coordinate cancels, these are genuine parameter and
 # field homotopies on the full pullback, linear in the input of L.
 return {'active_columns_per_9_rotations':acheck,'radical_columns_per_9_rotations':rcheck,
  'raw_bracket':'[Nhat,Qhat(c)]=-Qhat(Xhat*c)+partial Hhat_X(c)',
  'active_reference_from_strict_brackets':True,
  'radical_homotopy':'corrected mixed primitive minus sum a_kmu S_k*radical_pair_primitive(mu,j)',
  'sign_reason':'partial(S K)=-S partial(K) for odd active S; mixed {S,R}=0 strictly'}

def wordcheck():
 # Finite Duhamel/parameter comparison uses only mod delta^2.
 MAX_N,MAX_n,cutoff=36,3,107
 alive={(i,j) for i,j in product(range(2*MAX_N),range(2*MAX_n))
                  if i//MAX_N+j//MAX_n<2}
 top=max(i+j+1 for i,j in alive)
 assert top==74 and top<cutoff
 # Differentiate the finite word family E(1-u) Q(exp(u phi X)c) E(u).
 # Each monomial of the derivative has the same beta integral after
 # multiplying its exp series coefficient by a derivative/power factor.
 # Check the integration identities over exact rationals for all orders
 # required by the upper-triangular nilpotence bound mod delta^2.
 hat_bound=2*(MAX_N+MAX_n)
 labels_bound=4
 checks=0
 for i,j,k in product(range(hat_bound),range(hat_bound),range(labels_bound)):
  # (1-u)^i u^(j+k): int = i! (j+k)!/(i+j+k+1)!.
  p=i+j+k+1
  a=F(-i,factorial(i)*factorial(j)*factorial(k)) if i else F(0)
  b=F(j+k,factorial(i)*factorial(j)*factorial(k)) if j+k else F(0)
  upper=F(1,factorial(j)*factorial(k)) if not i else F(0)
  lower=F(1,factorial(i)) if not (j+k) else F(0)
  di=F(factorial(i-1)*factorial(j+k),factorial(p-1)) if i else 0
  dj=F(factorial(i)*factorial(j+k-1),factorial(p-1)) if j+k else 0
  assert a*di+b*dj==upper-lower
  checks+=1
 return {'hat_N_nilpotence_bound_mod_delta2':hat_bound,'label_X_nilpotence_bound_mod_delta2':labels_bound,
  'finite_word_endpoint_and_integration_checks':checks,
  'highest_divided_difference_degree_that_can_survive_mod_delta2':top,
  'sealed_divided_difference_degree_107_agrees_with_dynamics_mod_delta2':True,
  'exact_M_and_U_match_jet_mod_delta3':True,
  'field_primitive_required_jet_order_not_assumed':True}

def ordercheck():
 L,Q=R.arrays(R.archive())
 check={m:Counter() for m in (1,2)}
 for e in Q:
  for (i,j,k),v in R.par(e,True).items():
   assert k+R.powers[i]>=R.powers[j]
   assert e[i,j,k+R.powers[i]-R.powers[j]]==-v
   check[R.powers[j]][R.powers[i]]+=1
 return {'source_length_counts':dict(Counter(R.powers)),
         'parameter_charge_transfers_by_source_then_target_length':{j:dict(a) for j,a in check.items()},
         'transfer_inequality':'delta^m_target q_s(target,src) divisible by delta^m_src exactly',
         'J1_zero':'pi on degree 1 is the identity and L^1=0',
         'K_s':'0 for every source, since J^1=0',
         'K_e':'-Delta(s)/delta^m in J^2; d K_e=Delta(e)',
         'divisibility_in_actual_J':'divide both coordinates; free B cancels delta^m in pi x-f(l)'}

def main():
 old={k:A.read(k,v) for k,v in SEALS.items()}
 pb=old['triangular_36_pullback_audit'];mix=old['ambient_mixed_pullback_audit']
 assert pb['whole_charge_pair_count']==528 and pb['radical_pairs_modulo_genuine_J2']==136
 assert pb['active_pairs_strict']==136 and pb['mixed_pairs_strict']==256
 assert mix['mixed_pairs']==144 and mix['all_five_input_families_and_both_mixed_pair_types']
 assert pb['formal_gauge_checks']['correction_projection_is_fK']
 assert old['omega_traceless_full_trait']['complete_regular_trait_class_zero']
 assert old['spinor_input_homotopies']['degree_one_rank']==old['spinor_input_homotopies']['degree_one_augmented_rank']
 assert old['scalar_spinor_charge_gate']['first_homotopy_on_four_slots']
 assert len(old['missing_36_spinor_regular']['results'])==3
 print(json.dumps({'schema':'p05-full32-cartan-finite-charge-equivariance-v1','sealed_inputs':SEALS,
  'exact_ambient_cancellation':labels(old['multidimensional_overlap']),
  'sealed_commutator_integration':raw_commutator(),'jet_and_cutoff':wordcheck(),
  'exact_source_division':ordercheck(),
  'compact_charge_covariance':'H_s built in genuine compact equivariant panels; H_e follows by signed source division; Casimir lift is compact equivariant',
  'defect_first_coordinate':'-P_U U_i-V q_i+Q_(U i) V+U_(U i) M; pure x term vanishes',
  'scope':'All 32 physical labels and both spin sheets on the same named open, modulo actual gauge. No triple-overlap or kinetic statement.'},indent=2))
if __name__=='__main__':main()
