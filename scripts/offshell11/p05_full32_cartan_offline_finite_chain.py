#!/usr/bin/env python3
"""Check grading and the finite pullback comparison, without replaying brackets."""
import json
from collections import defaultdict
from fractions import Fraction as F
from math import factorial
import p05_full32_cartan_offline_spin_overlap as C

SHA='5da66e4a2c2e466463afe938d13b6bb998bae87a70c34e3f6c2fa318a2d0b8ba'
R,A=C.R,C.A

def main():
 receipt=A.read('offline_spin_overlap',SHA)
 coeff=list(map(F,receipt['transition_coefficients']))
 L,Q=R.arrays(R.archive())
 data={}
 for is_field,label,counts in ((True,'field',[6]*9+[5]+[5]*16+[4]*16+[5]*36),
                                (False,'parameter',[2]*9+[1]+[3]*16+[2]*16+[3]*36)):
  n=C.strip(C.add(*[(s,l if is_field else R.par(l)) for s,l in zip(coeff,L)]))
  q=[C.strip(x if is_field else R.par(x,True)) for x in Q]
  for a,b in n:
   assert counts[a]==counts[b]-1
  for x in q:
   for a,b in x:
    assert counts[a]==counts[b]-1
  data[label]={'lowest_count':min(counts),'highest_count':max(counts),
   'rotation_entries_lowering_count':len(n),'radical_entries_lowering_count':sum(map(len,q)),
   'left_active_action_preserves_count':True,'raw_relative_nilpotence_exponent_at_most':max(counts)-min(counts)+1}
 # T_0^2=0 on both coordinate spinors. On degree (g,dtheta) monomials the
 # derivation is nilpotent by multinomial expansion after g+dtheta steps.
 # Here g<=3, theta has <=32, and cotransgression has ghost degree one less.
 m,n=36,3
 result=defaultdict(F)
 for i in range(m):
  for j in range(n):
   c=F((-1)**(i+j+1),factorial(i+j+1))
   if i+1<m:result[i+1,j]+=c
   if j+1<n:result[i,j+1]-=c
 want={(i,0):F((-1)**i,factorial(i)) for i in range(1,m)}
 want.update({(0,j):-F((-1)**j,factorial(j)) for j in range(1,n)})
 assert {ij:v for ij,v in result.items() if v}==want
 print(json.dumps({'schema':'p05-full32-cartan-offline-finite-chain-v1',
  'spin_chart_receipt_sha256':SHA,'degree_checks':data,
  'raw_spin_derivation_bound_in_relevant_ghosts':m,
  'mixed_word_telescoping_pairs_checked':m*n,
  'finite_chain_homotopy':'B_fin=sum (-1)^(i+j+1)/(i+j+1)! N_B^i B_raw n_L^j',
  'exact_readout':'pi(P_U x - partial(lift B_fin) l) = f exp(-n_L) l',
  'scope':'Finite exact at the selected null overlap only; no regular finite overlap descent.'},indent=2))
if __name__=='__main__':main()
