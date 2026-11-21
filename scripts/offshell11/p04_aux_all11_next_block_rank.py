#!/usr/bin/env python3
"""Necessary A-to-A closure size preflight for the gauge-compatible P04 fit."""
from __future__ import annotations
import hashlib,json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
SOLUTION=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json'
GAUGE=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031/gauge_image_receipt.json'
FULL=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_full_e0.json'
OUT=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031/next_block_rank.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    s=json.loads(SOLUTION.read_text());g=json.loads(GAUGE.read_text());f=json.loads(FULL.read_text())
    assert s['total_bosonic_dimension_for_this_solution']==2387
    assert g['X_Kpsi_exact_image_rank']==352
    assert f['passed'] and f['transverse_exact_cells']==10485760
    # The added scalar X1 uses C Gamma_0, already in the hook1 degree-one
    # input channel, and hence cannot increase the joint gauge-image rank.
    A=2387;K_A=352;Aquot=A-K_A
    oldF=352;oldFquot=320;oldBquot=175
    result={'passed':True,'new_boson_dimension':A,'minimal_auxiliary_gauge_rank':K_A,
            'new_boson_minimal_gauge_quotient':Aquot,
            'old_fermion_fixed_gauge_quotient':oldFquot,
            'A_to_A_old_fermion_factor_rank_upper_bound':oldFquot,
            'A_to_A_translation_required_rank':Aquot,
            'A_to_A_rank_deficiency_without_new_fermions':Aquot-oldFquot,
            'minimum_additional_auxiliary_gauge_rank_if_no_new_fermions':Aquot-oldFquot,
            'minimum_new_fermion_classes_from_A_injection':Aquot-oldFquot,
            'minimum_new_fermion_classes_from_total_parity':oldBquot+Aquot-oldFquot,
            'strict_full32_minimum_additional_boson_classes':32768-(oldBquot+Aquot),
            'strict_full32_minimum_new_fermion_classes':32768-oldFquot,
            'equations':{
              'old_fermion':'U_old V_old + Y X = translation modulo K_psi (P04 solved)',
              'old_boson_to_auxiliary':'X U_old = 0 modulo K_A, unless new fields contribute',
              'auxiliary_to_old_boson':'V_old Y = 0 modulo old boson gauge, unless new fields contribute',
              'auxiliary_to_auxiliary':'X Y + V_new U_new = translation modulo K_A'},
            'scope':'At generic nonnull momentum, assuming displayed 352D minimal K_A is the only auxiliary gauge and old psi quotient320 is retained. Rank bounds are necessary only; full32 Clifford divisibility is stronger. Additional gauge/constraints or new fermions change the sector dimensions.',
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (SOLUTION,GAUGE,FULL)}}
    assert (Aquot,oldBquot+Aquot,result['A_to_A_rank_deficiency_without_new_fermions'],result['minimum_new_fermion_classes_from_total_parity'],result['strict_full32_minimum_additional_boson_classes'])==(2035,2210,1715,1890,30558)
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(Aquot,result['A_to_A_rank_deficiency_without_new_fermions'],result['strict_full32_minimum_additional_boson_classes'])
if __name__=='__main__':main()
