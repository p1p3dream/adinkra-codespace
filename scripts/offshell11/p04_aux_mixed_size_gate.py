#!/usr/bin/env python3
"""Necessary fermion-size bounds for the explicit 2,386-boson P04 correction."""
from __future__ import annotations
import hashlib,json
from pathlib import Path
from p04_aux330_composition_screen import gamma_data,product,SOURCE
ROOT=Path(__file__).resolve().parents[2]
SOLUTION=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031/solution_receipt.json'
OUT=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031/size_gate.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    G,C=gamma_data();M=product(C,G[0])
    assert len(M)==32 and sorted(t for t,z in M)==list(range(32))
    assert all(abs(z)==1 for t,z in M)
    assert all(M[M[i][0]][0]==i and M[M[i][0]][1]==M[i][1] for i in range(32))
    diagonal=[(i,z) for i,(t,z) in enumerate(M) if i==t and z]
    assert diagonal
    s=json.loads(SOLUTION.read_text())
    A=sum({'form1':11,'form2':55,'form3':165,'hook1':65,'hook2':429,'hook3':1430}[x['irrep']]
          *x['matrix_rank_minimum_copies_for_this_solution'] for x in s['per_irrep'])
    assert A==2386
    oldF=11*32;oldFquot=oldF-32
    oldB=66+165;oldBquot=(66-11)+(165-45)
    bounds={'new_fermion_raw_from_aux_injection':max(0,A-oldF),
            'new_fermion_classes_from_aux_injection':max(0,A-oldFquot),
            'new_fermion_raw_from_total_parity_balance':oldB+A-oldF,
            'new_fermion_classes_from_total_quotient_balance':oldBquot+A-oldFquot}
    assert bounds=={'new_fermion_raw_from_aux_injection':2034,
                    'new_fermion_classes_from_aux_injection':2066,
                    'new_fermion_raw_from_total_parity_balance':2265,
                    'new_fermion_classes_from_total_quotient_balance':2241}
    # A defective diagonal anticommutator entry is caught by an exact control.
    mutated=list(M);mutated[diagonal[0][0]]=(mutated[diagonal[0][0]][0],0)
    assert not all(abs(z)==1 for t,z in mutated)
    out={'passed':True,'generic_nonnul_reference':'p=e0','charge_anticommutator_matrix':'C Gamma_0 signed permutation',
         'charge_matrix_rank':32,'nonzero_diagonal_witness':diagonal[0],
         'old_fields':{'boson_raw':oldB,'fermion_raw':oldF,'boson_gauge_rank_at_nonnul':56,
                       'fermion_gauge_rank_at_nonnul':32,'boson_gauge_quotient':oldBquot,
                       'fermion_gauge_quotient':oldFquot},
         'new_boson_auxiliary_dimension':A,'necessary_bounds':bounds,
         'scope':'Conditional on Q^2=c I for a nonisotropic charge direction at generic nonnull momentum; no auxiliary gauge/constraints for raw bounds, Q-stable fixed old gauge for quotient bounds. Extra bosons or auxiliary gauge change the counts.',
         'one_entry_mutation_detected':True,
         'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (SOURCE,SOLUTION)}}
    OUT.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    print(bounds)
if __name__=='__main__':main()
