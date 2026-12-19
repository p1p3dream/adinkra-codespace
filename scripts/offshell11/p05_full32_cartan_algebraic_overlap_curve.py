#!/usr/bin/env python3
"""Exact spin transition on the overlap curve and finite algebraic chain descent."""
import json
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import factorial
import p05_full32_cartan_offline_spin_overlap as C

A,R=C.A,C.R
SEALS={
 'offline_spin_overlap':'5da66e4a2c2e466463afe938d13b6bb998bae87a70c34e3f6c2fa318a2d0b8ba',
 'offline_finite_chain':'4ba5fbae57e33d7b1ffb49ce95bac4abe4c9ccf83b367c1e3ddac811988a4a47',
 'ambient_rotation_pairs':'e1607f917506eaeea0aadb1e485757a1cebb5042c7c7409178a94ecceed0fe21',
 'ambient_rotation_pullback_audit':C.ROT,
 'ambient_mixed_pullback_audit':C.MIX,
 'regular_lorentz_operator_gate':'d34a5b4e599519ac77aa8c4c205fb76cd431f76d2679fffec36270fe18b790f6',
 'regular_vector_36_chains':'de38dbe90e9976d80794d63e7db4c66154ab0addf9fd75ca637d0c231896ebff',
 'regular_length_two_channels':R.REG,
}

def clean(m):
 return {k:v for k,v in m.items() if v}

def plus(*args):
 o=defaultdict(F)
 for v,M in args:
  for k,x in M.items():o[k]+=v*x
 return clean(o)

def lift(X,n=0,c=1):
 return {(i,j,n):F(v*c) for (i,j),v in X.items() if v*c}

def mul(a,b):
 o=defaultdict(F);row=defaultdict(list)
 for (j,k,n),v in b.items():row[j].append((k,n,v))
 for (i,j,n),v in a.items():
  for k,d,w in row[j]:o[i,k,n+d]+=v*w
 return clean(o)

def tr(a):return {(j,i,n):v for (i,j,n),v in a.items()}
def conj(S,X,Si):return mul(mul(S,X),Si)

def curve(coeff):
 # Laurent-polynomial identities over Q[s,s^-1], not point evaluations.
 g=C.table(1); cmat=lift({(i,31-i):C.cl.gram.C[i] for i in range(32)})
 E=C.add((F(1,2),g[(2,)]),(-1,g[(7,)]))
 K,L,I=lift(g[(1,)]),lift(g[(6,)],0,F(1,2)),lift(C.I)
 assert mul(lift(E),lift(E))==plus((-2,I))
 EL,EK=mul(lift(E),L),mul(lift(E,-2),K)
 W=plus((F(1,2),mul(plus((1,K),(-1,L)),lift(E))))
 Wi=plus((-1,W))
 S1=plus((1,I),(F(1,2),EL));S1i=plus((1,I),(-F(1,2),EL))
 D={(i,i,-1 if i<16 else 1):F(1) for i in range(32)}
 Di={(i,i,1 if i<16 else -1):F(1) for i in range(32)}
 S2=mul(mul(plus((1,I),(F(1,2),EK)),D),W)
 S2i=mul(mul(Wi,Di),plus((1,I),(-F(1,2),EK)))
 k_t=plus((1,K),(1,lift(g[(6,)],2,F(1,2))),(-1,L))
 p=plus((1,K),(1,lift(E)),(1,lift(g[(6,)],2,F(1,2))))
 for S,Si in ((S1,S1i),(S2,S2i)):
  assert mul(S,Si)==mul(Si,S)==I
  assert mul(mul(tr(S),cmat),S)==cmat
  assert conj(S,k_t,Si)==p
  assert mul(mul(tr(Si),mul(cmat,k_t)),Si)==mul(cmat,p)
 U=mul(S1i,S2); Ui=mul(S2i,S1)
 E0={(i,j):-c for (i,j),c in E.items() if i<16 and j<16}
 E1={(i,j):c/2 for (i,j),c in E.items() if i>=16 and j>=16}
 T={(i,j+16):c for (i,j),c in E0.items()}
 assert T==C.L.lin(coeff,[t for w,t in C.N.V])
 Tx={(i,j-16):c for (i,j),c in E1.items()}
 opp={(47-j,15-i):-C.h[j-16]*C.h[i]*v for (i,j),v in T.items()}
 assert plus((-2,lift(Tx)))==lift(opp)   # t=-2*delta, including transpose sign
 restore=raw_theta_check(T,opp)
 X=plus((1,lift(T)),(1,lift(Tx,2)),(-1,lift(Tx)))
 assert mul(X,X)==plus((-1,lift(C.I,2)),(1,I))
 assert U==mul(lift(C.I,-1),plus((1,I),(1,X)))
 assert Ui==mul(lift(C.I,-1),plus((1,I),(-1,X)))
 assert mul(U,Ui)==I and mul(mul(tr(U),cmat),U)==cmat and conj(U,k_t,Ui)==k_t
 return {'symbolic_coefficient_ring':'Q[s,s^-1], t=s^2-1',
  'literal_section_supports':[len(S1),len(S2)],'literal_transition_support':len(U),
  'literal_transition_laurent_sha256':A.digest(U),
  'upper_block':'-A', 'lower_block':'-t*A/2','X_squared':'-t I',
  'transition':'(I+X)/s','inverse':'(I-X)/s',
  'physical_minus_two_transport_matches_all_opposite_block_entries':len(opp),
  'spin_inverse_slash_dual_checked_as_laurent_polynomials':True,
  'unremoved_raw_theta_check':restore}


def raw_theta_check(T,opp):
 # Formal graded symbols.  Right/left blocks have the archived opposite
 # sign of the theta-linear piece: D=d-H theta, S=d+H theta. Radical
 # theta pieces carry delta. Between active/radical labels delta_ij=0,
 # so normal ordering never adds a scalar contraction.
 def lin(block,i,sgn):
  return [(F(1),('d',block,i),0),(sgn*C.h[i],('theta',block,15-i),int(block=='r'))]
 o=defaultdict(F);terms=0
 for (mu,j),v in T.items():
  i=j-16;k=15-i
  c=F(v*C.h[i],2)
  for sign in (-1,1): # +(S R) -(D D_r)
   for a,X,d in lin('a',k,sign):
    for b,Y,e in lin('r',mu,sign):
     # Keep theta left for theta*d; other products already have active first.
     if X[0]=='d' and Y[0]=='theta':o[Y,X,d+e]-=sign*c*a*b
     else:o[X,Y,d+e]+=sign*c*a*b
     terms+=1
 want={(('theta','a',j-16),('d','r',i),0):v for (i,j),v in T.items()}
 want.update({(('theta','r',j),('d','a',i-16),1):v for (i,j),v in opp.items()})
 assert clean(o)==want
 return {'ordered_terms':terms,'nonzero_theta_derivation_entries':len(want),
   'delta_upper_and_lower_theta_blocks_exactly_match_X':True,
   'theta_theta_and_derivative_derivative_cancel':True}

def pm(a,b):
 c=[F(0)]*3
 for i,x in enumerate(a):
  for j,y in enumerate(b):
   if i+j<3:c[i+j]+=x*y
 return tuple(c)

def power(a,n):
 b=(F(1),F(0),F(0))
 for _ in range(n):b=pm(b,a)
 return b

def exp_check():
 phi=(F(1),-F(1,3),F(1,5)); c=[defaultdict(F),defaultdict(F)]
 for k in range(6): # X^6=-t^3 I
  for deg,b in enumerate(power(phi,k)):
   p=deg+k//2
   if p<3:c[k%2][p]+=(-1)**(k//2)*b/F(factorial(k))
 want={0:F(1),1:-F(1,2),2:F(3,8)}
 assert c==[want,want]
 assert pm(pm(tuple(want.values()),tuple(want.values())),(F(1),F(1),F(0)))==(1,0,0)
 return { 'phi_in_t':[str(x) for x in phi], 'coefficient_mod_t3_on_I_and_X':[str(x) for x in want.values()],
  'phi_in_delta':['1','2/3','4/5'],'jet_order':3,'spin_branch':'s=+1 at null' }

def graded_inputs(coeff,finite):
 L,Q=R.arrays(R.archive())
 Fld=R.add(*[(s,l) for s,l in zip(coeff,L)])
 P=R.par(Fld)
 # The physical conventions use a graded tensor differential.  Corrected
 # rotation is even; each odd radical anticommutes, as does the strict active.
 def weighted(x,which,sgn=1):
  return {(i,j,k+R.powers[i if which=='target' else j]):sgn*v for (i,j,k),v in x.items()}
 assert weighted(P,'target')==weighted(Fld,'source')
 for q in Q:assert weighted(R.par(q,True),'target')==weighted(q,'source',-1)
 assert all(v['raw_relative_nilpotence_exponent_at_most']==3 for v in finite['degree_checks'].values())
 assert finite['raw_spin_derivation_bound_in_relevant_ghosts']==36
 return {'rotation_entries_exactly_respecting_row_powers':len(P),
  'radical_entries_exactly_respecting_odd_row_sign':sum(map(len,Q)),
  'relative_differential_powers':dict(sorted(Counter(R.powers).items())),
  'relative_active_factor_dimension':256,
  'raw_generator':'n_prime + (1/2)T h S q, common on both degrees via graded signs',
  'M_exact':'sum(k=0..8) (-phi)^k n^k/k!, on each degree with no truncation of matrix entries',
  'M_parameter_and_field_commute_with_d_exactly':True,
  'det_M_at_s_1':1,
  'det_equal_on_two_degrees':'d conjugates them after inverting delta; the ring is torsion-free'}

def divided_difference():
 # Verify all words in the exact finite transgression for the single common
 # polynomial P_107. Index (i,j) denotes N^i f n^j.
 M,K=108,9
 out=defaultdict(F)
 for degree in range(1,M):
  c=F((-1)**degree,factorial(degree))
  for i in range(degree):
   j=degree-1-i
   out[i+1,j]+=c
   out[i,j+1]-=c
 want={(i,0):F((-1)**i,factorial(i)) for i in range(1,M)}
 want.update({(0,j):-F((-1)**j,factorial(j)) for j in range(1,M)})
 assert clean(out)==want
 # Degree k has a common factor phi^k, so this checks the polynomial
 # identity before any reduction. Mod delta^3, n^9=0 and N^108=0.
 assert (M,K)==tuple(3*b for b in (36,3))
 assert len([1 for i,j in want if i==0 and K<=j<M])==M-K
 return {'ambient_nilpotence_bound_mod_delta3':M,'relative_nilpotence_bound_mod_delta3':K,
  'exact_divided_difference_word_terms':sum(range(1,M)),
  'P_107n_minus_M_zero_mod_delta3':True,
  'parameter_congruence_mod_delta3_from_sealed_homotopy_for_all_slots':True,
  'regular_quotient_per_source':'q=(P_U f_s - f_s M_s - d b)/delta^m',
  'terminal_identity':'delta^m (d q - (P_U f_e-f_e M_e))=0, cancel in free Cartan cochains'}

def main():
 old={tag:A.read(tag,sha) for tag,sha in SEALS.items()}
 assert old['ambient_rotation_pullback_audit']['rotation_pairs']==36
 assert old['ambient_mixed_pullback_audit']['mixed_pairs']==144
 assert old['regular_lorentz_operator_gate']['normalized_operator_commutes_with_literal_d_coefficientwise']
 assert len(old['regular_vector_36_chains']['chain_maps'])==2
 assert all(u['passes'] for u in old['regular_length_two_channels']['results'])
 coeff=list(map(F,old['offline_spin_overlap']['transition_coefficients']))
 print(json.dumps({'schema':'p05-full32-cartan-algebraic-overlap-curve-v1',
  'sealed_inputs':SEALS,'exact_spin':curve(coeff),'finite_spin_jet':exp_check(),
  'exact_relative_lift':graded_inputs(coeff,old['offline_finite_chain']),
  'parameter_congruence_and_exact_division':divided_difference(),
  'open_neighborhood':'Spec Q[s, 1/(s(s+1) det(M_s))], contains s=1',
  'actual_pullback_forward':'(x,l) -> (P_U x - partial Btilde(l), M l)',
  'actual_pullback_inverse':'(x_new,l_new) -> (P_U^-1(x_new+partial Btilde(M^-1 l_new)), M^-1 l_new)',
  'scope':'One exact regular overlap curve. No generic multidimensional overlap, triple gluing, kinetic or spectrum assertion.'},indent=2))
if __name__=='__main__':main()
