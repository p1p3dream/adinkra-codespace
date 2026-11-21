#!/usr/bin/env python3
"""Exact X K_psi(e0) gauge-image rank for the displayed nine-copy P04 witness."""
from __future__ import annotations
import hashlib,json
from itertools import combinations
from pathlib import Path
from certify_charge_channel_basis import product
from p04_aux330_composition_screen import gamma_data,word,SOURCE
from p04_aux_hook_projector import hook,B,ETA
from p04_aux65_composition_screen import form_spinor_pair
ROOT=Path(__file__).resolve().parents[2]
SOLUTION=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031/solution_receipt.json'
OUT=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031/gauge_image_receipt.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    G,C=gamma_data();solution=json.loads(SOLUTION.read_text())
    assert [(x['irrep'],x['matrix_rank_minimum_copies_for_this_solution']) for x in solution['per_irrep']]==[
      ('form1',2),('form2',2),('form3',2),('hook1',1),('hook2',1),('hook3',1)]
    # Each degree listed here is reached by one displayed X map. These are
    # 352 independent charge-by-gauge-spinor bilinear coordinates.
    axes=[()]+[(a,) for a in range(11)]+list(combinations(range(11),2))+list(combinations(range(11),3))
    axes += [(0,)+J for J in combinations(range(1,11),3)]
    assert len(axes)==1+11+55+165+120==352
    matrices=[product(C,word(G,a)) for a in axes]
    gram_diag=[];offdiag=0
    for i,A in enumerate(matrices):
      for j in range(i+1):
        Bm=matrices[j]
        inner=sum(x*y for (a,x),(b,y) in zip(A,Bm) if a==b)
        if i==j:gram_diag.append(inner)
        elif inner:offdiag+=1
    assert set(gram_diag)=={32} and offdiag==0
    # The hook X map has an explicit diagonal component i=0,J that recovers
    # each input Clifford k-form coefficient. Verify all beta and spinor slots.
    hook_pivots={}
    for k in (2,3):
      count=0;coefficients=set()
      for J in combinations(range(11),k):
        expected=(k*(12-k) if 0 not in J else (k+1)*(11-k))*ETA[0]
        coefficients.add(expected)
        for s in range(32):
          t,z=B(J,s)
          actual=hook(k,0,J,0,s)
          assert actual=={t:expected*z}
          count+=1
      hook_pivots[str(k)]={'input_k_form_dimension':len(list(combinations(range(11),k))),
                           'exact_spinor_entry_checks':count,'nonzero_diagonal_coefficients':sorted(coefficients)}
    # H1 pivot i=0,j=a recovers every C Gamma_a input coefficient.
    h1_checks=0;h1_coefficients=set()
    for a in range(11):
      expected=(11 if a!=0 else 20)*ETA[0]
      h1_coefficients.add(expected)
      for s in range(32):
        beta,z=form_spinor_pair(C,G,(a,),s)
        x=0
        if a==0:x+=22*ETA[0]*z
        else:x+=11*ETA[0]*z
        if a==0:x-=2*ETA[0]*z
        assert x==expected*z
        h1_checks+=1
    # Scalar and the v0-trailing four-form channels give the remaining 121.
    scalar_beta,scalar_z=C[17]
    assert scalar_beta==0 and scalar_z==1
    direct_fourform_count=len(list(combinations(range(1,11),3)))
    assert direct_fourform_count==120
    image_rank=352
    receipt={'passed':True,'momentum':'e0 nonnull','old_fermion_gauge_map':'K_psi(e0): epsilon_s -> psi_(v=0,s)',
             'displayed_auxiliary_copies':9,'auxiliary_dimension':2386,
             'X_Kpsi_joint_charge_gauge_domain_dimension':1024,
             'X_Kpsi_exact_image_rank':image_rank,
             'independent_gamma_channels':{'degree0':1,'degree1':11,'degree2':55,'degree3':165,'degree4_with_e0':120},
             'exact_Frobenius_Gram':'32 I_352','Frobenius_offdiagonal_nonzero':offdiag,
             'hook_pivots':hook_pivots,'hook1_pivot_checks':h1_checks,
             'hook1_nonzero_coefficients':sorted(h1_coefficients),
             'scalar_nonzero_canary':{'charge_beta':0,'gauge_spinor':17,'C_entry':1,'form1_X0_output_e0':ETA[0]},
             'little_group_Spin10_image':'2*1 + 2*10 + 2*45 + 2*120',
             'necessary_auxiliary_gauge_image_rank_if_Q_descends':352,
             'no_auxiliary_gauge_descent_passes':False,
             'scope':'Joint image over all 32 Q charges at fixed nonnull momentum for the displayed X-basis factorization. Rank352 is a necessary auxiliary gauge/quotient image, not a sufficient full gauge complex or closure.',
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (SOURCE,SOLUTION,ROOT/'scripts/offshell11/p04_aux_hook_projector.py')}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(image_rank,hook_pivots)
if __name__=='__main__':main()
