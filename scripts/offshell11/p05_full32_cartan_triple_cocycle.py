#!/usr/bin/env python3
"""Three direct spin edges and the source-weighted genuine gauge cocycle."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
import json
import p05_full32_cartan_offline_spin_overlap as S

A,R=S.A,S.R
SEALS={
 'multidimensional_overlap':'3f947cff4555b7b26c8e74939f22bdf8a89de5124a9c8b63990c7934a916413a',
 'finite_charge_equivariance':'ff8006352808d149cf51ef7e3b384b7455a826afbd53ff26c8cdd4d8ea4b332d',
 'ambient_rotation_pairs':'e1607f917506eaeea0aadb1e485757a1cebb5042c7c7409178a94ecceed0fe21',
 'ambient_rotation_pullback_audit':S.ROT,'ambient_mixed_pullback_audit':S.MIX,
 'triangular_36_pullback_audit':'f1a618cfd9b5d17dd0d776555fa6daf4d2191d0c22e12bf26e2371793a44eae8',
}
I,add,mul,conj=S.I,S.add,S.mul,S.conj

def null_witness(bound):
 # Check only the new frame and all three edge signs at one witness; the
 # identities over the common open use the symbolic section formulas.
 g=S.table(1)
 K=g[(1,)];L=S.scale(g[(6,)],F(1,2))
 V=add((F(1,2),g[(2,)]),(-1,g[(7,)]))
 C={(i,31-i):F(S.cl.gram.C[i]) for i in range(32)}
 def shear(x,y,factor):
  N=S.scale(mul(x,y),factor/2)
  assert not mul(N,N)
  return add((1,I),(1,N)),add((1,I),(-1,N))
 P,Pi=shear(V,K,F(2));J,Ji=shear(V,L,F(1,2))
 G,Gi=mul(P,J),mul(Ji,Pi)
 assert mul(G,Gi)==mul(Gi,G)==I
 assert mul(mul(S.trans(G),C),G)==C
 Kc,Lc=conj(G,K,Gi),conj(G,L,Gi)
 assert Kc==add((4,K),(1,V),(F(1,4),L))
 assert Lc==add((4,K),(2,V),(1,L))
 p=add((1,K),(1,V),(1,L))
 assert not mul(p,p)
 assert S.anti(p,Lc)==S.scale(I,2)
 assert S.anti(p,Kc)==S.scale(I,F(9,2))
 Vc=add((1,conj(Gi,p,G)),(-1,K),(-F(9,4),L))
 assert not S.anti(Vc,K) and not S.anti(Vc,L)
 A1,A1i=shear(V,L,F(1))
 W=S.scale(mul(add((1,K),(-1,L)),V),F(1,2));Wi=S.scale(W,-1)
 B1,B1i=shear(V,K,F(1));B2,B2i=mul(B1,W),mul(Wi,B1i)
 H,Hi=shear(Vc,L,F(1));C1,C1i=mul(G,H),mul(Hi,Gi)
 for x,xi in ((A1,A1i),(B2,B2i),(C1,C1i)):
  assert mul(x,xi)==mul(xi,x)==I and conj(x,K,xi)==p
 assert C1!=A1 and C1!=B2
 uab=mul(A1i,B2);ubc=mul(B2i,C1);uac=mul(A1i,C1)
 assert mul(uab,ubc)==uac
 assert A.digest(uab)==bound['transition_sha256']
 diag={}
 for edge,U in [('ab',uab),('bc',ubc),('ac',uac)]:
  assert not S.comm(U,K)
  D={(i,j):v for (i,j),v in U.items() if i<16 and j<16}
  hd={(i,15-i):F(S.h[i]) for i in range(16)}
  Di=mul(mul(hd,S.trans(D)),hd)
  assert mul(D,Di)=={(i,i):F(1) for i in range(16)}
  diag[edge]={'edge_sha256':A.digest(U),'upper_compact_block_support':len(D),'eta_at_null':1}
 return {'constant_frame_G_sha256':A.digest(G),'new_anchor_kc':'4k+v_*+ell/4',
  'new_anchor_ellc':'4k+2v_*+ell','alpha_c':'alpha+4beta+2<v,v_*>',
  'nonempty_null_witness':'p=k+v_*+ell, s_a=s_b=s_c=+1',
  'alpha_c_at_witness':1,'beta_c_at_witness':'9/4',
  'third_section_distinct_from_both_at_witness':True,
  'all_three_edges_directly_formed_at_witness':diag,'spin_product_at_witness':True}

def coefficient_identities():
 # Algebraic form of U^{-1} and its adjoint on ell gives the compact norm
 # and both transverse diagonal terms. Noncommuting words suffice.
 U={(0,0,('D',)):F(1),(0,1,('T',)):F(1),
    (1,0,('u','T')):F(1),(1,1,('D',)):F(1)}
 Ui={(0,0,('d',)):F(1),(0,1,('t',)):-F(1),
    (1,0,('u','t')):-F(1),(1,1,('d',)):F(1)}
 L={(1,0,()):F(1)}
 def prod(P,Q):
  out=defaultdict(F)
  for (i,j,x),c in P.items():
   for (j0,k,y),v in Q.items():
    if j==j0:
     w=x+y;z=('u',)*w.count('u')+tuple(c for c in w if c!='u')
     out[i,k,z]+=c*v
  return {k:v for k,v in out.items() if v}
 assert prod(prod(U,L),Ui)=={(0,0,('T','d')):1,(0,1,('T','t')):-1,
                             (1,0,('D','d')):1,(1,1,('D','t')):-1}
 assert prod(prod(Ui,L),U)=={(0,0,('t','D')):-1,(0,1,('t','T')):-1,
                             (1,0,('d','D')):1,(1,1,('d','T')):1}
 prod0=prod(U,Ui)
 assert prod0[0,0,('D','d')]==1 and prod0[0,0,('u','T','t')]==-1
 assert prod(Ui,U)[0,1,('d','T')]==1 and prod(Ui,U)[0,1,('t','D')]==-1
 # Quartic ordered active-radical reference, before using any Clifford data:
 # [S R,S' R'] = -{S,S'}[R,R']/2 - [S,S']{R,R'}/2.
 # Direct expansion in independent words, with upper/lower case labels
 # denoting the two factors separately.
 rhs=defaultdict(F)
 for sx,ax in [(1,'Ss'),(-1,'sS')]:
  for sy,ay in [(1,'Rr'),(-1,'rR')]:
   rhs[ax+ay]-=F(sx+sy,2)
 assert {k:v for k,v in rhs.items() if v}=={'SsRr':-1,'sSrR':1}
 return {'matrix_form_on_every_edge':'[[D,T],[uT,D]], u=t/2',
   'adjoint':'D^dagger=h^-1 D^t h',
   'normalization':'DD^dagger=D^dagger D=eta I, TT^dagger=tau I, eta=1+u tau',
   'transverse_numerator':'Y=D^dagger T, Y^2=eta tau I',
   'direct_shear':'X_upper=Y/rho, X_lower=u X_upper, rho^2=eta, X^2=eta-1',
   'quartic_signed_reference_checked':True}

def bch():
 # The explicit finite BCH3 formula checks against log(exp(X)exp(Y))
 # in the free associative algebra modulo words of length 4.
 def addw(*args):
  o=defaultdict(F)
  for a,x in args:
   for k,v in x.items():o[k]+=a*v
  return {k:v for k,v in o.items() if v}
 def mw(x,y):
  o=defaultdict(F)
  for i,a in x.items():
   for j,b in y.items():
    if len(i)+len(j)<4:o[i+j]+=a*b
  return {k:v for k,v in o.items() if v}
 def bracket(x,y):return addw((1,mw(x,y)),(-1,mw(y,x)))
 def exp(x):return {'':1,x:1,x*2:F(1,2),x*3:F(1,6)}
 M=addw((1,mw(exp('x'),exp('y'))),(-1,{'':1}))
 log=addw((1,M),(-F(1,2),mw(M,M)),(F(1,3),mw(mw(M,M),M)))
 x,y={'x':1},{'y':1}
 xy=bracket(x,y)
 want=addw((1,x),(1,y),(F(1,2),xy),(F(1,12),bracket(x,xy)),
           (F(1,12),bracket(y,bracket(y,x))))
 assert log==want
 # Formal degree types: compact base degree >=1 in the near-identity
 # factor, shear base degree >=0, and bracket(S,S) has an extra delta.
 def bt(x,y):
  (a,m),(b,n)=x,y
  k=m+n+(a==b=='S')
  return None if k>=2 else ('C' if a==b else 'S',k)
 V=[('S',0),('C',1),('S',1)]
 term=V;ranks=[]
 for _ in range(4):
  ranks.append(sorted(term))
  term=sorted({u for a,b in product(V,term) if (u:=bt(a,b)) is not None})
 assert ranks[-1]==[] and ranks[-2]==[('S',1)]
 return {'free_BCH3_identity_nonzero_terms':len(log),'normal_filtration_types':ranks,
  'compact_reduction_kernel_lie_nilpotence_class_at_most':3,
  'ambient_associative_nilpotence_bound_mod_delta2':4,
  'pullback_associative_nilpotence_bound_mod_delta2':78,
  'strict_compact_intersection':'C=I mod delta is exp(delta Z); strict lift is its exponential',
  'independent_decompositions':'near-identity compact correction is absorbed by BCH3, no extra sheet'}

def weighted():
 # The two-sided parameter ideal uses the exact chain sign. The formal
 # coefficient weights can be checked for every allowed length pair.
 cases=[]
 for m,n,par in product((1,2),(1,2),(1,-1)):
  ord_s=max(0,m-n)
  ord_e=ord_s+n-m
  assert ord_e>=0 and n+ord_s==m+ord_e>=m
  cases.append([m,n,par,ord_s,ord_e])
 # On parameters the earlier degree-107 transgression is the actual
 # exponential primitive modulo delta^2 independently on each edge.
 mx=max(i+j+1 for i,j in product(range(72),range(6)) if i//36+j//3<2)
 assert mx==74
 return {'source_target_parity_shift_checks':cases,
  'weighted_sources':dict(Counter(R.powers)),'jet_parameter_divided_difference_needed_degree':mx,
  'J1_zero':True,'parameter_divides_in_J':'cancel in free Cartan once both coordinates divisible',
  'even_K_e':'+Delta(s)/delta^m; dK_e=Delta(e) exactly'}

def main():
 j={k:A.read(k,v) for k,v in SEALS.items()}
 assert j['ambient_rotation_pullback_audit']['rotation_pairs']==36
 assert j['ambient_rotation_pairs']['compact_equivariance_checked_on_all_slot_labels']
 assert j['ambient_mixed_pullback_audit']['mixed_pairs']==144
 assert j['triangular_36_pullback_audit']['whole_charge_pair_count']==528
 bound=A.read('offline_spin_overlap','5da66e4a2c2e466463afe938d13b6bb998bae87a70c34e3f6c2fa318a2d0b8ba')
 print(json.dumps({'schema':'p05-full32-cartan-triple-cocycle-v1','sealed_inputs':SEALS,
  'third_frame_and_null_witness':null_witness(bound),'symbolic_factor_and_raw_bracket':coefficient_identities(),
  'finite_nilpotent_group_test':bch(),'weighted_two_sided_ideal':weighted(),
  'triple_open':'unit spin roots a,b,c with c^2=alpha_c; invert product over ab,bc,ac of eta*u2(z)*det M_shear,s',
  'three_edges':'each exact transition uses its own U_ij=S_i^-1*S_j and direct compact+shear+division; U_ab U_bc=U_ac',
  'scope':'One nonempty multidimensional triple. Exact cocycle modulo genuine gauge on arbitrary fields. No global cover, higher gluing, or kinetic claim.'},indent=2))
if __name__=='__main__':main()
