#!/usr/bin/env python3
"""Derive null spinor field readouts from the certified field-generator rotations."""
import argparse,json
from collections import defaultdict
from fractions import Fraction as F
import p05_full32_cartan_enlarged_null_parameter_spinors as P

A,Q,B,O,N,cl=P.A,P.Q,P.B,P.O,P.N,P.cl

def main():
 ap=argparse.ArgumentParser()
 ap.add_argument('field_receipt_sha256')
 args=ap.parse_args()
 r=A.read('enlarged_null_field_rotations',args.field_receipt_sha256)
 all_pass=all(x['compatible'] for x in r['field_screens'])
 c=F(next(x['shared_allowed_coefficient'] for x in r['field_screens'] if x['input']=='omega_v' and x['type']==1))
 H,I=Q.A.Q.metric()
 h=cl.pc.metric_signs()
 # Project R omega_v onto its actual 16 with the normalized low spectator basis.
 coeff=defaultdict(F)
 for a in range(9):
  for (b,e),vals in O.bylabel.items():
   for j,v in vals.items():
    if j<16:coeff[a,j,e]+=c*I.get(9*a+b,0)*v
 coeff=B.clean(coeff)
 # The restored term is S times the already verified physical radical readout.
 Uv=defaultdict(F);Us=defaultdict(F)
 for a,(_,T) in enumerate(N.V):
  for (mu,j),x in T.items():
   i=j-16;k=15-i;f=F(x*h[i],2)
   for s,row in enumerate(O.bases[:16]):
    for (v,e),z in row.items():
     if e==15-mu:Uv[a,k,v,s]+=f*h[mu]*z
   Us[a,k,mu]+=f
 assert A.read('null_rotation_obstruction',O.A.ROT)['signed_right_clifford_commutators_verified']==9*16
 rr=A.read('spinor_input_homotopies',P.SP)
 assert rr['checked_H_e_polynomial_degrees']==[0,1,2]
 ns=A.read('scalar_spinor_charge_gate','a19e2591be64172c92819dce09eb472663d7ed1e4be0408d07230d69caead2a0')
 assert ns['R_sym_chi_equals_delta_h_omega']
 print(json.dumps({
  'schema':'p05-full32-cartan-enlarged-null-field-descendants-v1',
  'field_generator_receipt_sha256':args.field_receipt_sha256,
  'vector_generator_scalar_coefficient':str(c),
  'corrected_rotation_chi_s_is_boundary':True if all_pass else None,
  'corrected_rotation_chi_v_to_packed_chi_s':({
   'support':len(coeff),'sha256':A.digest(coeff),
   'entries':[(a,b,e,str(v)) for (a,b,e),v in sorted(coeff.items())]} if all_pass else None),
  'restored_active_term':{
    'omega_v_nonzero_coefficients':len(B.clean(Uv)),
    'omega_s_nonzero_coefficients':len(B.clean(Us)),
    'chi_v_and_chi_s_boundary_at_null':True,
    'coefficient_sha256':[A.digest(B.clean(x)) for x in (Uv,Us)]},
  'scope':'Derived cohomology transport at null; no extension along the trait or general Lorentz descent.'},indent=2))
if __name__=='__main__':main()
