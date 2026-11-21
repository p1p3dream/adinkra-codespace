#!/usr/bin/env python3
"""Audit the grade-ten generic height formula without double s dressing."""
from pathlib import Path
import hashlib
import json

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
OLD=P06/'actual-image-curvature-fourform-grade10-regular-hom-inventory.json'
H0=P06/'actual-image-curvature-fourform-grade10-q6-theta22-40010-h0-independent-audit.json'
H2=P06/'actual-image-curvature-fourform-grade10-q5-h2-three-hook-independent-audit.json'
OUT=P06/'actual-image-curvature-fourform-grade10-height-formula-correction-independent-audit.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    old,h0,h2=[json.loads(p.read_text()) for p in (OLD,H0,H2)]
    rows=[]
    for r in old['complete_irrep_rows']:
        q,s=r['momentum_degree'],r['s_power']
        d=22-2*q
        offset=q-1-d//2
        n=max(0,-offset)
        n+=(n+offset)&1
        corrected=2*n+offset
        assert corrected==r['first_height_lower_bound']-2*s
        rows.append({'q':q,'s_power':s,'irrep':r['irrep'],
                     'multiplicity':r['hom_multiplicity'],
                     'corrected_generic_lower_bound':corrected,
                     'old_incorrect_lower_bound':r['first_height_lower_bound']})
    candidates=[r for r in rows if r['corrected_generic_lower_bound']==0]
    assert sum(r['multiplicity'] for r in candidates)==6
    assert len(candidates)==4
    assert h0['selected_value']==473932800 and h2['determinant']==7377973508505600000000
    receipt={'schema':'p06-grade10-height-formula-correction-independent-audit-v1',
             'passed':True,'generic_h0_candidate_multiplicity':6,
             'generic_h0_rows':candidates,
             'literal_q6_40010_h0_cell_nonzero':473932800,
             'three_primitive_q5_h2_submatrix_determinant':h2['determinant'],
             'old_h0_family_uniqueness_and_h2_three_coefficient_elimination_superseded':True,
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (OLD,H0,H2)},
             'scope':'The generic q-degree height formula already includes explicit s dressing through q=primitive+2s. Subtracting 2s from old bounds reveals five additional possible h0 source copies. Exact filtered jets may remove them, but old inventory alone cannot force q6 40010 coefficient zero in a full38-source combination. The three q5 h2 target rows remain a valid submatrix, not a family-level elimination.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),candidates)

if __name__=='__main__':main()
