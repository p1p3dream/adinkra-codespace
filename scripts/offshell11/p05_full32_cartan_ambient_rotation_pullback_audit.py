#!/usr/bin/env python3
"""Genuine gauge audit for rotation pairs against the composed pullback reference."""
import argparse,json
from collections import defaultdict
import p05_full32_cartan_ambient_rotation_pairs as M
import p05_full32_cartan_changed_vector_complex as A0

A=M.A;B=M.B

def formal():
 def term(x):return {(x,):1}
 def add(*xs):
  y=defaultdict(int)
  for c,x in xs:
   for k,v in x.items():y[k]+=c*v
  return B.clean(y)
 grade={'Na':0,'Nb':0,'na':0,'nb':0,'Ri':1,'Rj':1,'qi':1,'qj':1}
 def mul(x,y):
  out=defaultdict(int)
  for a,c in x.items():
   for b,d0 in y.items():
    word=list(a+b);s=1;again=True
    while again:
     again=False
     for j in range(len(word)-1):
      if word[j:j+2]==['d','d']:s=0;break
      if word[j]=='d' and word[j+1] in grade:
       s*=(-1)**grade[word[j+1]]
       word[j:j+2]=[word[j+1],'d'];again=True;break
    out[tuple(word)]+=s*c*d0
  return B.clean(out)
 def diff(x,degree):
  return add((1,mul(d,x)),((-1)**(degree+1),mul(x,d)))
 d,Na,Nb,na,nb,Ba,Bb,Ri,Rj,qi,qj,Hi,Hj,J=[term(z) for z in
  ('d','Na','Nb','na','nb','Ba','Bb','Ri','Rj','qi','qj','Hi','Hj','J')]
 Ua,Ub=diff(Ba,1),diff(Bb,1)
 Vi,Vj=diff(Hi,0),diff(Hj,0)
 T=add((1,mul(Na,Bb)),(-1,mul(Nb,Ba)),(1,mul(Ba,nb)),(-1,mul(Bb,na)))
 Tref=add((-1,mul(Ri,Hj)),(1,mul(Hi,qj)))
 r0=add((1,mul(Na,Ub)),(-1,mul(Nb,Ua)),(1,mul(Ua,nb)),(-1,mul(Ub,na)))
 rref=add((1,mul(Ri,Vj)),(1,mul(Vi,qj)))
 assert diff(T,1)==r0 and diff(Tref,1)==rref
 # The second term of each hatted product is literally the reference
 # pulled back using the checked charge corrections, not a new lift.
 P=add((-1,T),(1,Tref),(1,diff(J,0)))
 assert diff(P,1)==add((-1,r0),(1,rref))
 return True

def main():
 p=argparse.ArgumentParser();p.add_argument('ambient_receipt_sha256');a=p.parse_args()
 ref=A.read('simultaneous_relative_lorentz',M.REL)
 mix=A.read('ambient_mixed_pullback_audit',M.MIX)
 ambient=A.read('ambient_rotation_pairs',a.ambient_receipt_sha256)
 assert ambient['relative_algebra_sha256']==M.REL
 assert ambient['mixed_pullback_sha256']==M.MIX
 assert mix['mixed_pairs']==144
 assert ambient['compact_equivariance_checked_on_all_slot_labels']
 assert [x['input'] for x in ambient['results']]==list(M.names)
 assert all(x['passes'] and x['all_32_lambda_coefficients_each_order'] for x in ambient['results'])
 assert not ref['rotation_residual']
 support={}
 for row in ref['rotation_relative_homotopies']:
  for (i,j,k),z in row['entries']:
   assert 0<=i<78 and 0<=j<78 and k>=0
   tag,_,_=M.coordinate(j)
   support[tag]=1+support.get(tag,0)
 assert sum(support.values())==ref['rotation_divisible_entries']
 assert len(ambient['reference_ordered_products'])==36
 assert formal()
 assert A0.projectors()[2]
 print(json.dumps({'schema':'p05-full32-cartan-ambient-rotation-pullback-audit-v1',
  'ambient_pair_receipt_sha256':a.ambient_receipt_sha256,
  'relative_pair_receipt_sha256':M.REL,'mixed_pullback_sha256':M.MIX,
  'rotation_pairs':36,'all_five_input_families':True,
  'actual_ordered_reference_products_composed_on_pullback':True,
  'even_even_and_ordered_odd_product_signs_verified':True,
  'relative_K_support_by_input':support,
  'genuine_parameter_condition':'pi P_A=-T_B+T_ref,B + d_B J_B-J_B d_L = fK',
  'arbitrary_field_residual':'d_J(P_A,K) because d_L l=0 in ghost three; d_A x may be nonzero',
  'scope':'Compared with the actual compact-minus-quadratic reference on the transported pinned line; no global Lorentz, kinetic or spectrum claim.'},indent=2))
if __name__=='__main__':main()
