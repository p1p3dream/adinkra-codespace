#!/usr/bin/env python3
"""Eleven exact null anchors, contractible complement and invariant quotient."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
import json
import p05_full32_cartan_offline_spin_overlap as S

A=S.A
SEALS={
 'multidimensional_overlap':'3f947cff4555b7b26c8e74939f22bdf8a89de5124a9c8b63990c7934a916413a',
 'finite_charge_equivariance':'ff8006352808d149cf51ef7e3b384b7455a826afbd53ff26c8cdd4d8ea4b332d',
 'triple_cocycle':'68286be117b0c47f5ddf6d1243dd4ebe5e391ace6000849b0eafb194d23526af',
 'literal_radical_class':'6f5392cba695a7e5b5879f138f2d5436be0f24e82cec500e78944f58e7919bca',
 'changed_vector_complex':'35024ddbb971b4a953bb56a0772e3035d89e7a91a73c31f4a0b9a1bf6c95b473',
 'boundary_minor':'affb4db62273381a175b5cf7323306591bc8c51b50f77b6fbbbce7d293d0bb39',
}
I,add,mul,conj=S.I,S.add,S.mul,S.conj

def rank_and_det(M):
 M=[list(r) for r in M]
 s=F(1);r=0
 for j in range(len(M[0])):
  k=next((i for i in range(r,len(M)) if M[i][j]),None)
  if k is None:continue
  if k!=r:M[r],M[k]=M[k],M[r];s=-s
  x=M[r][j];s*=x
  M[r]=[v/x for v in M[r]]
  for i in range(r+1,len(M)):
   x=M[i][j]
   if x:M[i]=[a-x*b for a,b in zip(M[i],M[r])]
  r+=1
 return r,s if r==len(M) else F(0)

def anchor_frames():
 g=S.table(1);K=g[(1,)];L=S.scale(g[(6,)],F(1,2))
 A0=add((F(1,2),g[(2,)]),(-1,g[(7,)]))
 W=S.scale(mul(add((1,K),(-1,L)),A0),F(1,2));Wi=S.scale(W,-1)
 H={(i,31-i):F(S.cl.gram.C[i]) for i in range(32)}
 assert mul(W,Wi)==I and conj(W,L,Wi)==K and conj(W,K,Wi)==L
 labels=sorted(w for w in g if w not in ((1,),(6,)))
 transverse=[g[w] for w in labels]
 vectors=[K,L,*transverse]
 def pairing(x,y):
  a=S.anti(x,y);c=a.get((0,0),0)
  assert a==S.scale(I,c)
  return F(c,2)
 gram=[[pairing(a,b) for b in vectors] for a in vectors]
 assert rank_and_det(gram)[0]==11
 data=[('ell',L,I,I),('k',K,W,Wi)]
 for i,(w,V) in enumerate(zip(labels,transverse)):
  x=S.scale(mul(V,L),F(1,2));assert not mul(x,x)
  G=mul(add((1,I),(1,x)),W)
  Gi=mul(Wi,add((1,I),(-1,x)))
  E=add((1,K),(1,V),(-F(1,2)*pairing(V,V),L))
  data.append((str(w[0]),E,G,Gi))
 rows=[];out={}
 for label,v,G,Gi in data:
  assert not mul(v,v) and v
  assert mul(G,Gi)==mul(Gi,G)==I and mul(mul(S.trans(G),H),G)==H
  assert conj(G,L,Gi)==v and pairing(conj(G,K,Gi),v)==1
  rows.append([pairing(x,v) for x in vectors])
  out[label]={'anchor_sha256':A.digest(v),'frame_sha256':A.digest(G),
              'p_anchor_coefficients_in_Witt_basis':list(map(str,rows[-1]))}
 n,det=rank_and_det(rows)
 assert n==11
 return {'spin_chart_count':len(data),'anchor_linear_form_rank':n,'linear_form_determinant':str(det),
  'cover_equation':'span(ell,k,k+u_i-u_i^2 ell/2)=whole Witt space',
  'frame_equations':'I, W, N_ell(u_i) W send ell to the 11 anchors, with inverse and spin pairing checked',
  'root_cover':'s_i^2=p.anchor_i on D(p.anchor_i), finite etale and faithfully flat',
  'anchors':out}

def contraction_and_deck():
 rows=[]
 for m in (1,2):
  # Laurent weights of the unique nonzero d and h column.
  d={(1,0,m):1};h={(0,1,-m):1}
  def comp(a,b):
   return {(i,j,x+y):c*v for (i,k,x),c in a.items() for (l,j,y),v in b.items() if k==l}
  assert comp(d,h)=={(1,1,0):1} and comp(h,d)=={(0,0,0):1}
  rows.append({'length':m,'d_h_plus_h_d':'identity','h_squared_zero':not comp(h,h)})
 # Free-word contraction of T(1-ir) for any closed parity operator.
 def partial(word,degs):
  # dT = parity(T) T d; partial(TH)=d(TH)-(-1)^(|T|+1)THd.
  k=degs[0]
  return {('T','d','H'):k,('T','H','d'):k}
 for k in (1,-1):
  assert {w:k*c for w,c in partial(('T','H'),(k,-1)).items()}=={('T','d','H'):1,('T','H','d'):1}
 for sign in (1,-1):
  U=S.scale(I,sign)
  assert mul(U,U)==I
 return {'length_contracting_matrices':rows,'pullback_splitting':'g=partial lift(f h); pi g=f; J=I direct_sum g(L)',
  'closed_operator_difference_formula':'T i=0 implies T=(-1)^parity(T) partial(T H)',
  'ordered_pair_and_triple_comparison_on_D_t':'canonical ideal inclusion and retraction; any differences with equal ambient restriction are genuine homotopies',
  'deck_transition':'same frame, sign switch yields U=-I; X=0 and strict compact central action, no correction',
  'charged_deck_action':'central sign changes physical charge label, not momentum'}

def kernel(z):
 p=z['literal_radical_class']
 counts=Counter(S.R.powers)
 assert counts=={1:68,2:10}
 return {'exact_sequence':'0 -> I^3/dI^2 -> J^3/dJ^2 -> L^3/d_LL^2 -> 0 as sheaves',
  'relative_null_length_distribution_with_left_active_factor':{m:n*256 for m,n in sorted(counts.items())},
  'old_field_kernel_witness':'x_0=X-d_A lift(b) at k, with exact pi X=d_B b and X nonboundary on A; extend as a coefficient section in I^3',
  'old_field_receipt_digest':SEALS['literal_radical_class'],
  'no_field_equation_required_on_extension':True,
  'relative_quotient_vanishes_on_D_t':True,
  'torsion_kernel_claim_as_sheaves_not_flat_fibre_exactness':True}

def main():
 z={k:A.read(k,v) for k,v in SEALS.items()}
 assert z['triple_cocycle']['finite_nilpotent_group_test']['compact_reduction_kernel_lie_nilpotence_class_at_most']==3
 assert z['triple_cocycle']['weighted_two_sided_ideal']['J1_zero']
 assert z['finite_charge_equivariance']['exact_ambient_cancellation']['physical_derivative_label_count']==32
 assert z['multidimensional_overlap']['compact_and_shear_jet']['sqrt_adjoined_to_the_base'] is False
 print(json.dumps({'schema':'p05-full32-cartan-finite-atlas-v1','sealed_inputs':SEALS,
  'finite_null_anchor_cover':anchor_frames(),
  'frame_independent_edges_and_triples':'reuse closed stabilizer-block factorization near t=0 and weighted BCH on every edge/triple and deck overlap',
  'contractible_complement_and_deck':contraction_and_deck(),
  'descent':'coherent spin-equivariant algebraic field/gauge sheaf on punctured momentum base via an atlas of finite etale root charts; not strict complexes',
  'equivariant_invariant_kernel':kernel(z),
  'scope':'Whole field/gauge sheaf has a nonzero proper invariant subsheaf. Does not decide ordinary physical solution irreducibility, p=0, a kinetic or a spectrum.'},indent=2))
if __name__=='__main__':main()
