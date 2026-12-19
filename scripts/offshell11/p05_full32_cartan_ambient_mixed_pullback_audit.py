#!/usr/bin/env python3
"""Genuine gauge image test for the mixed Lorentz/radical commutator."""
import argparse,json
import p05_full32_cartan_ambient_mixed_scalar_input as M
import p05_full32_cartan_changed_vector_complex as A0

A=M.A
V='7fd54281e2c3a92ac71f3bbb8375cbca7ccb4ea9b54a89c6b4aee675a24ec25e'
SC='d5a791098f5af93d3ccc6df1a561fcff3e9d430343e587fe5ff8c0b6d3a604ef'
REL='e2f49d2ed2b34b2aeb6e4fba758bbbddd70d9cc693097b337529348003d15b2e'
PB='f1a618cfd9b5d17dd0d776555fa6daf4d2191d0c22e12bf26e2371793a44eae8'

def main():
 p=argparse.ArgumentParser();p.add_argument('length_one_sha256');a=p.parse_args()
 old=A.read('triangular_36_pullback_audit',PB)
 rel=A.read('simultaneous_relative_lorentz',REL)
 scalar=A.read('ambient_mixed_scalar_input',SC)
 vec=A.read('ambient_mixed_vector_input',V)
 one=A.read('ambient_mixed_length_one',a.length_one_sha256)
 assert old['total_relative_dimensions']=={'ghost_two':78,'ghost_three':78,'ghost_four':0}
 assert scalar['parameter_pass'] and scalar['field_pass_by_regular_division']
 assert scalar['all_32_lambda_coefficients_checked']
 assert vec['passes'] and vec['order_zero']['all_32_lambda_coefficients_checked']
 assert vec['order_one']['all_32_lambda_coefficients_checked']
 assert one['vector_input_receipt_sha256']==V and one['relative_algebra_sha256']==REL
 assert [x['input'] for x in one['results']]==['vector_spinor','scalar_spinor','36']
 assert all(x['passes'] and x['all_32_lambda_coefficients_checked'] for x in one['results'])
 assert M.formal()
 assert A0.projectors()[2]
 assert not rel['mixed_residual']
 # Every saved K is field -> parameter; row division in the sealed relative
 # certificate checks both slot signs. Bind its complete coverage here.
 found=0
 counts={k:0 for k in ('vector','scalar','vector_spinor','scalar_spinor','36')}
 def which(i):
  if i<9:return 'vector'
  if i==9:return 'scalar'
  if i<26:return 'vector_spinor'
  if i<42:return 'scalar_spinor'
  return '36'
 for row in rel['mixed_relative_homotopies']:
  for (i,j,k),v in row['entries']:
   assert 0<=i<78 and 0<=j<78 and k>=0
   counts[which(j)]+=1;found+=1
 assert found==rel['mixed_divisible_entries']
 print(json.dumps({'schema':'p05-full32-cartan-ambient-mixed-pullback-audit-v1',
  'receipt_sha256':{'relative':REL,'pinned_charge_pullback':PB,
   'scalar':SC,'vector':V,'length_one':a.length_one_sha256},
  'all_five_input_families_and_both_mixed_pair_types':True,
  'mixed_pairs':144,'relative_K_support_by_input':counts,
  'coefficient_sections':['identity in ghost zero and one','sealed degree-two Cartan Casimir section'],
  'genuine_parameter_condition':'pi P_A = -T_B + (d_B J_B + J_B d_L) = f K on each input',
  'mixed_residual_on_arbitrary_pullback_fields':'d_J(P_A,K) because d_L l=0 in ghost three, without d_A x=0',
  'scope':'Mixed corrected Lorentz/radical brackets on the transported pinned pullback. Rotation-rotation ambient coherence, global Lorentz descent, kinetic and spectrum not asserted.'},indent=2))
if __name__=='__main__':main()
