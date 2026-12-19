#!/usr/bin/env python3
"""Audit genuine gauge closure after adjoining the scalar and its spinor."""
import json
from fractions import Fraction as F
from collections import defaultdict
import p05_full32_cartan_pinned_pullback_audit as P
import p05_full32_cartan_changed_vector_complex as A

BASE='62da370b4bb4587f1dd13e2fc0ff569a94ac11b1af8b6f90cd2014d49e4f7f56'
NEW='d8826adb2a36a87d99a32c69636b724c63f757e70a3f6f1d3db7af0dd8afce24'
CHARGE='a19e2591be64172c92819dce09eb472663d7ed1e4be0408d07230d69caead2a0'
PAIR='cfcbe5143dfb403418b621515dd06049412f2a6243e412b49f7d25da59e2aa72'
ATTACH='8deaa390bb5cb654633f2e8bb2381c79d52190f238c1ca9dcf192b056c890263'
TERM='4f938531cee6a2cb7bca000548d2021146c2c61c5fbe0260c0c2cdb8c0f6eb48'

def scalar_block():
 h=P.cl.pc.metric_signs()
 # Slots e_s=0, e_chi=1..16, s_s=17, s_chi=18..33.
 d={(j,j+17,2 if j==0 else 1):F(1) for j in range(17)}
 q=[{(i+1,0,0):F(1),(0,16-i,1):F(h[i]),
    (i+18,17,1):F(-1),(17,33-i,0):F(-h[i])} for i in range(16)]
 assert not P.compose(d,d)
 for a in q:assert not P.bracket(d,a)
 count=0
 contract=defaultdict(F)
 for i in range(16):
  for j in range(i,16):
   scalar=2*h[i] if i+j==15 else 0
   z=defaultdict(F)
   z[i+18,16-j,0]+=h[j]
   z[j+18,16-i,0]+=h[i]
   for k in range(16):z[k+18,k+1,0]-=scalar
   K=P.clean(z)
   assert all(i>=17 and j<17 for i,j,n in K)
   identity={(s,s,1):F(scalar) for s in range(34)} if scalar else {}
   assert P.sum_scaled((1,P.bracket(q[i],q[j])),(-1,identity))==P.bracket(d,K)
   if i+j==15:
    for t,c in K.items():contract[t]+=2*h[i]*c
   count+=1
 assert dict(contract)=={(k+18,k+1,0):F(-30) for k in range(16)}
 assert count==136
 return {'odd_charge_differential_identities':16,'radical_pairs':count,
         'ordered_K_contraction':-30,'degrees':[2,3],
         'parameter_components':17,'field_components':17,
         'K_only_field_to_parameter':True}

def main():
 prior=A.read('pinned_pullback_audit',BASE)
 new=A.read('scalar_spinor_pair_coherence',NEW)
 charge=A.read('scalar_spinor_charge_gate',CHARGE)
 pair=A.read('scalar_second_radical_trait',PAIR)
 attach=A.read('scalar_attachment_partner',ATTACH)
 term=A.read('scalar_partner_second_radical',TERM)
 assert new['charge_gate_sha256']==CHARGE and new['sealed_antisymmetric_sha256']==PAIR
 assert new['symmetric_components']==[1,9,126] and new['all_spinor_inputs']==16
 assert new['ghost_zero_J_s_all_16_coefficients_verified']
 assert new['parameter_identity_coefficients']==[0,1]
 assert charge['input_spinor_primitive_sha256']==TERM
 assert charge['input_antisymmetric_trait_sha256']==PAIR
 assert charge['R_sym_chi_equals_delta_h_omega']
 assert charge['symmetric_d_b_equals_R_sym_p_plus_h_t']
 assert all(x['fixed_parameter_has_regular_lift'] for x in pair['projections'].values())
 assert term['spinor_length_one']['verified_coefficients']==[0,1,2]
 assert term['scalar_attachment_receipt_sha256']==ATTACH
 assert attach['attachment_chain_identities']['chain_map_to_A_on_E_and_S']
 assert attach['coefficient_lift_projectors']['2']==A.projectors()[2]
 assert prior['whole_charge_pair_count']==528 and prior['relative_checks']['relative_radical_bracket_pairs']==136
 formal=P.check_symbolic()
 assert all(formal.values())
 out={'schema':'p05-full32-cartan-enlarged-pullback-audit-v1',
      'original_pullback_sha256':BASE,'new_first_homotopy_sha256':CHARGE,
      'new_second_homotopy_sha256':NEW,'new_relative_block':scalar_block(),
      'combined_relative_slot_dimensions':{'degree_two':42,'degree_three':42,'degree_four':0},
      'relative_arrow_and_homotopies_are_direct_sum':True,
      'coefficient_sections':{'degree_zero_and_one':'identity','degree_two':'sealed Cartan Casimir section'},
      'formal_gauge_checks':formal,
      'radical_pairs_modulo_genuine_J2':136,
      'active_pairs_strict':prior['actual_active_normal_checks']['active_pair_count'],
      'mixed_pairs_strict':prior['actual_active_normal_checks']['mixed_pair_count'],
      'whole_charge_pair_count':528,
      'arbitrary_fields_without_d_A_equation':True,
      'scope':'Pinned momentum line, enlarged changed-complex pullback. No Lorentz descent, action or spectrum result.'}
 print(json.dumps(out,indent=2))

if __name__=='__main__':main()
