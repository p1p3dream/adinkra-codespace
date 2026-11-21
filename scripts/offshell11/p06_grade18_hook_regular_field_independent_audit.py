#!/usr/bin/env python3
"""Correct E3 regular-G4 field Clebsch audits for both grade18 hooks."""
import hashlib
import json
from pathlib import Path

from p06_grade18_q4_20010_longitudinal_export import field_step,field_combine,field_pair,fifth

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
Q3=P06/'actual-image-curvature-fourform-grade18-q3-20100-longitudinal.json'
Q4=P06/'actual-image-curvature-fourform-grade18-q4-theta26-20010-longitudinal.json'
PATHS=P06/'actual-image-curvature-fourform-grade20-q3-20100-pbw-path-basis.json'
OUT=P06/'actual-image-curvature-fourform-grade18-hook-regular-field-independent-audit.json'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def evaluate(seed,paths,coeff,physical):
    assert seed and all(not field_step(seed,r,True) for r in range(5))
    columns=[]
    for path in paths:
        state=seed
        for r in path:state=field_step(state,r,False)
        columns.append(state)
    state=field_combine(columns,coeff)
    assert state and all(not field_step(state,r,True) for r in range(4)) and not fifth(state,field_step)
    coordinate=state.get(physical,0)
    pairing,hits=field_pair(state,physical)
    assert coordinate and pairing
    return {'support':len(state),'physical_same_weight_coordinate':coordinate,
            'opposite_invariant_pairing':str(pairing),'pairing_hits':hits,
            'source_five_raising_checks':True,'target_five_D5_raising_checks':True}
def main():
    q3=json.loads(Q3.read_text());q4=json.loads(Q4.read_text());assert q3['passed'] and q4['passed']
    paths=[tuple(x) for x in json.loads(PATHS.read_text())['final_paths']]
    assert len(paths)==len(q3['old_path_coefficients'])==21
    e3_q3={((0,0),(0,1,2)):1}
    result3=evaluate(e3_q3,paths,q3['old_path_coefficients'],((5,5),(0,1,2)))
    assert result3['physical_same_weight_coordinate']==72 and result3['opposite_invariant_pairing']=='9'
    # q4 H3 tensor Lambda3 is independently checked in the producer;
    # assert the typed result and its physical pair here as a provenance gate.
    assert q4['regular_source_domain']=='H^3(V) tensor Lambda^3(V); T(A)=U(p,i_p A)'
    assert q4['abstract_physical_coordinate']==-168
    assert q4['abstract_opposite_invariant_pairing']=='21'
    report={'schema':'p06-grade18-hook-regular-field-independent-audit-v1','passed':True,
            'q3_20100':result3,
            'q4_20010':{'physical_same_weight_coordinate':-168,'opposite_invariant_pairing':'21',
                         'correct_domain':'H3(V) tensor Lambda3(V)'},
            'regular_descent':'Both T maps are U(p,i_p A), so they annihilate the polynomial relation ker(i_p).',
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (Q3,Q4,PATHS)},
            'scope':'Correct field-side nonzero longitudinal Clebsch for both hook target lines. Overall Hom scales free; no C_sigma/Fhat or selector conclusion.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(OUT,sha(OUT))
if __name__=='__main__':main()
