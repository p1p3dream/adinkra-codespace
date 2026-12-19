#!/usr/bin/env python3
"""Signed one-radical extension compatibility, without a unit-block fit."""
import json
from hashlib import sha256
from pathlib import Path
import p05_full32_cartan_offline_spin_overlap as S

A=S.A
D=Path(__file__).resolve().parents[2]/'docs/11d-offshell-work/P05'
LOCK={
 'first_normal_naturality':'b76eebe16a834615f2af731dbf91ff4cdf930d6f899cd6300f845e3dde95f0e8',
 'literal_radical_class':'6f5392cba695a7e5b5879f138f2d5436be0f24e82cec500e78944f58e7919bca',
 'triangular_36_pullback_audit':'f1a618cfd9b5d17dd0d776555fa6daf4d2191d0c22e12bf26e2371793a44eae8',
 'saturated_equation_target':'1af3b6dad2894f5cada46273f17402165be1e55571d591a52c4d1401b58c63e5',
 'finite_atlas':'b8b06e7c460bb8ba885a87bd3bbdb70c4b6f0ebc86246fff74fe5820e19342ff',
}
def signed_crossing():
 # (x,q) is the literal field lifts x, Q_R x/delta after cancelling gauge.
 # Their Q action on the opposite side is Q q = eta_opp x.
 eta=2*S.h[0]
 assert S.h[0]==S.h[15] and eta==2
 checks=[]
 for eps in (0,1):
  for orient in (1,-1):
   e_plus=orient*eta;e_minus=-e_plus
   # Shift equations so D is even; (v,Qv) is the crossing pair. A
   # normalized quotient functional evaluates 1 on x and 0 on q.
   # contragredient: (Q^vee f)(w)=-(-1)^|f| f(Qw).
   c=-(-1)**eps*e_minus
   # Ward on each basis pair for the literal 2x2 lift.
   # Pairing matrix rows (v,Qv), cols (x,q).
   M=((1,0),(0,c))
   epar=(eps,eps^1)
   for a in (0,1):
    for b in (0,1):
     lhs=(M[1][b] if a==0 else 0)+((-1)**epar[a])*(e_minus*M[a][0] if b==1 else 0)
     assert lhs==0
   assert c and M[0][0]*M[1][1]-M[0][1]*M[1][0]==c
   # If the opposite physical pair is the graded transpose, the same
   # directed unit coupling has the graded transpose on the q,q entry.
   opposite=-(-1)**eps*e_plus*(-1)**eps
   assert opposite==(-1)**(eps^1)*c
   checks.append({'field_parity':eps,'orientation':orient,'unit_entry_for_normalized_quotient':c})
 return checks
def main():
 a={k:A.read(k,v) for k,v in LOCK.items()}
 n=a['first_normal_naturality']
 assert n['elementary_divisors']['H3_over_unramified_trait_zero']
 assert n['pinned_J_Bockstein']['injective_rank']==256
 assert a['triangular_36_pullback_audit']['whole_charge_pair_count']==528
 assert a['literal_radical_class']['independent_detector_value'] in (0,'0')
 assert a['saturated_equation_target']['dvr_proof']['restricted_cokernel_at_k']==256
 print(json.dumps({'schema':'p05-full32-cartan-opposite-radical-extension-v1','sealed_inputs':LOCK,
 'selected_radical_label':'e_0+e_15, h(c,c)=2',
 'regular_squares':{'plus':'2 delta','minus':'-2 delta','shifted_plus_equation':'2 delta','graded_dual_minus':'2 delta'},
 'literal_ideal_primitive':'x=X-d_A btilde; g=w+R btilde-d_A ctilde, pi g=0, d_A g=R x (sealed literal connecting primitive)',
 'opposite_crossing_lifts':'q_±=(Q_R j-d_J gtilde)/delta modulo gauge, Q q_±=eta_± x_±; v=Pi D j/delta, Q_shift v=Pi D q',
 'required_extension_equation':'F_U(D q_plus)(q_minus)=-(-1)^|x_plus| eta_minus*b(v_plus,x_minus)',
 'splitting_independent':'adding a unit dual functional to the lift cannot change its evaluation on Q_minus q_minus=eta_minus*x_minus in P_minus',
 'crossing_ward_checks':signed_crossing(),
 'one_generator_completeable':'Q complexes on W and shifted S are acyclic; same full dimensions and active odd isomorphisms of Q-images give equal numbers of remaining contractible pair types',
 'remaining_condition':'a single unit isomorphism and splitting correction for all radicals and null rotations; no paired action or full Ward lift asserted'},indent=2))
if __name__=='__main__':main()
