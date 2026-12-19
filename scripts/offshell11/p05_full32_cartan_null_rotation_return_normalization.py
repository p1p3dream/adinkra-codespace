#!/usr/bin/env python3
"""Compare the literal parameter coefficient to the charge-commutator prediction."""
import json
from fractions import Fraction as F
from itertools import product
import p05_full32_cartan_enlarged_null_parameter_spinors as P

A,Q,O,cl=P.A,P.Q,P.O,P.cl
PARAM='245e7539b9a8ea182a3f15ba98f275d7b5701534996adde66c9e050ff14ecc7f'

def main():
 rec=A.read('enlarged_null_parameter_spinors',PARAM)
 prior=A.read('null_lorentz_parameter_screen',Q.A.LOR_SHA)
 assert tuple(x['isotype'] for x in prior['results'])==(1,44,36)
 assert all(x['degree_one_rank']==x['degree_one_augmented_rank'] for x in prior['results'][1:])
 assert rec['z_rotation_trace_reproduces_literal_sigma']
 c=F(1,9)
 ss,scale,inv=P.standard()
 h=cl.pc.metric_signs()
 G,g=Q.A.Q.metric()
 assert sum(G.get(i,0)*x for i,x in g.items())==9
 rr=A.read('spinor_input_homotopies',P.SP)
 B=[{(v,s):F(a)*scale[s] for v,s,a in row} for row in rr['B_i_matrix_sparse']]
 coeff=F(rec['screens'][0]['coefficient_in_allowed_ps'])
 assert coeff==c
 C={}
 for a,s,w in product(range(9),range(16),range(16)):
  # Stored scalar-spinor family label e is h_e times the physical input 15-e.
  e=15-w;l=inv[e]
  p=coeff*h[w]*O.bases[l].get((a,ss[s]),0)/scale[l]
  if p:C[a,s,w]=p
 for a,j,s in product(range(9),range(16),range(16)):
  lhs=h[j]*C.get((a,s,15-j),0)
  rhs=c*sum(g.get(9*a+v,0)*B[j].get((v,s),0) for v in range(9))
  assert lhs==rhs
 print(json.dumps({'schema':'p05-full32-cartan-null-rotation-return-normalization-v1',
   'literal_parameter_receipt_sha256':PARAM,
   'raw_trace_coefficient':str(c),
   'packed_scalar_spinor_conversion':'p_pack[e]=h[e]*p_phys[15-e]',
   'ordered_identity_coefficients':9*16*16,'nonzero_coefficients':len(C),
   'candidate_return_sha256':A.digest(C),
   'scope':'Charge commutator cross-check of the already certified literal null parameter return, not a boundary proof.'},indent=2))
if __name__=='__main__':main()
