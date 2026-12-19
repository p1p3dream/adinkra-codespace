#!/usr/bin/env python3
"""Audit genuine pinned pullback gauge closure for the triangular 36 extension."""
import json
from fractions import Fraction as F
import p05_full32_cartan_missing_36_relative_bracket as D
import p05_full32_cartan_pinned_pullback_audit as P
import p05_full32_cartan_changed_vector_complex as A0

W=D.W; A=W.A; h=W.h
PAIR='f8b143eda0709bf0f4eb325a4b68a52f4b0424ff61446a0ce8e0c1f9954c388e'
BR='d39504f84659bc3153998d957d6af2fafc00daeea5be273bd971a0de0b17a72d'
OLD='fc28e61e7268ab32f9660352fe0292f52032d8e1fb132a16724a491a503d3049'

def rel():
 C,ds,f=W.gamma_return()
 # indices 0..16 old scalar/spinor, 17..52 new antisymmetric labels.
 # Parameter slot indices are the corresponding field slots plus 53.
 ab=[9*i+j for i in range(9) for j in range(i+1,9)]
 d={(j,j+53,2 if j==0 else 1):F(1) for j in range(53)}
 q=[]
 for i in range(16):
  M={(i+1,0,0):F(1),(0,16-i,1):F(h[i]),
     (i+54,53,1):F(-1),(53,69-i,0):F(-h[i])}
  for k,w in enumerate(ab,start=17):
   for j in range(16):
    c=C[i].get((w,j),0)
    if c:
     M[j+1,k,0]=c
     M[j+54,k+53,0]=-c
  q.append(M)
 def new(X):return {k:v for k,v in X.items() if k[1]%53>=17}
 for Q in q:assert not new(P.bracket(d,Q))
 for i in range(16):
  for j in range(i,16):
   s=2*h[i] if i+j==15 else 0
   six={(k,k,1):F(s) for k in range(106) if k%53>=17} if s else {}
   K={(k+53,k,0):F(-s) for k in range(17,53)} if s else {}
   assert P.sum_scaled((1,new(P.bracket(q[i],q[j]))),(-1,six))==P.bracket(d,K)
 return {'new_parameter_and_field_slots_each':36,'new_bracket_pairs_checked':136,
  'unmodified_old_columns':True,'K_on_new_inputs':'-2 h times parameter on fields; zero on parameters'}

def main():
 old=A.read('enlarged_pullback_audit',OLD)
 new=A.read('missing_36_pair_coherence',PAIR)
 br=A.read('missing_36_relative_bracket',BR)
 bio=W.read_beta()
 assert old['arbitrary_fields_without_d_A_equation'] and old['whole_charge_pair_count']==528
 assert new['relative_bracket_sha256']==BR and new['regular_pair_pass']
 assert new['parameter_normal_coefficients_checked']==[0,1]
 assert new['all_32_lambda_coefficients_tested'] and new['fixed_H_parameter_solves_at_null']
 assert br['K_ordered_contraction']==-32
 assert bio['d_T_equals_delta_Omega_verified_coefficients']==[0,1,2]
 assert bio['d_Omega_zero_verified_coefficients']==[0,1,2]
 section=A0.projectors()[2]
 assert section
 forms=P.check_symbolic()
 assert all(forms.values())
 print(json.dumps({'schema':'p05-full32-cartan-triangular-36-pullback-audit-v1',
  'old_pullback_sha256':OLD,'new_pair_coherence_sha256':PAIR,'literal_length_one_map_sha256':W.BETA,
  'triangular_relative_checks':rel(),'total_relative_dimensions':{'ghost_two':78,'ghost_three':78,'ghost_four':0},
  'genuine_parameter_condition':'pi(-T_ij+d_A Jlift-Jlift d_L)=fK_ij for both relative blocks',
  'coefficient_sections':['identity in ghost zero and one','sealed Casimir Cartan section in ghost two'],
  'formal_gauge_checks':forms,'radical_pairs_modulo_genuine_J2':136,
  'active_pairs_strict':136,'mixed_pairs_strict':256,'whole_charge_pair_count':528,
  'arbitrary_fields_without_d_A_equation':True,
  'scope':'Triangular extension along the pinned momentum line only. No Lorentz descent or action and no spectrum claim.'},indent=2))
if __name__=='__main__':main()
